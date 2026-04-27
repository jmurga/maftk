// binary.rs

use colored::*;
use csv::ReaderBuilder;
use flate2::write::{DeflateDecoder, DeflateEncoder};
use flate2::Compression;
use noodles_bgzf as bgzf;
use glob::glob;
use indicatif::{ProgressBar, ProgressStyle};
use lru::LruCache;
use polars::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs::File;
use std::error::Error;
use std::io::{BufRead, Read, Write};
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::time::Instant;
use std::{collections::HashSet, path::Path};
use tracing::{info, warn};

use hgindex::{GenomicDataStore, Record, RecordSlice};

use crate::io::{InputStream, MafReader, OutputStream, Strand};
use crate::statistics::{
    calc_alignment_block_statistics, compare_bases, is_gap, AlignmentStatistics, RegionStats,
};

// Species dictionary to avoid storing repetitive strings
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SpeciesDictionary {
    // Maps species name to its index
    pub(crate) species_to_index: HashMap<String, u32>,
    // Maps index back to species name
    index_to_species: Vec<String>,
}

impl Default for SpeciesDictionary {
    fn default() -> Self {
        Self::new()
    }
}

impl SpeciesDictionary {
    pub fn new() -> Self {
        Self {
            species_to_index: HashMap::new(),
            index_to_species: Vec::new(),
        }
    }

    pub fn get_or_insert(&mut self, species: String) -> u32 {
        if let Some(&idx) = self.species_to_index.get(&species) {
            idx
        } else {
            let idx = self.index_to_species.len() as u32;
            self.index_to_species.push(species.clone());
            self.species_to_index.insert(species, idx);
            idx
        }
    }

    pub fn get_species(&self, idx: u32) -> Option<&str> {
        self.index_to_species.get(idx as usize).map(|s| s.as_str())
    }

    pub fn get_index(&self, name: &str) -> Option<u32> {
        self.species_to_index.get(name).copied()
    }

    pub fn len(&self) -> usize {
        self.index_to_species.len()
    }

    pub fn is_empty(&self) -> bool {
        self.index_to_species.is_empty()
    }
}

pub type ChromDictionary = SpeciesDictionary;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct StoreMetadata {
    pub species: SpeciesDictionary,
    pub chroms: ChromDictionary,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CompressedText(Vec<u8>);

impl CompressedText {
    pub fn new(text: &str) -> Result<Self, Box<dyn std::error::Error>> {
        let mut encoder = DeflateEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(text.as_bytes())?;
        Ok(CompressedText(encoder.finish()?))
    }

    pub fn decompress(&self) -> Result<String, Box<dyn std::error::Error>> {
        // Use a pre-allocated buffer sized for typical alignments
        let mut decoder = DeflateDecoder::new(Vec::with_capacity(1024 * 16));
        decoder.write_all(&self.0)?;
        let bytes = decoder.finish()?;
        String::from_utf8(bytes).map_err(|e| e.into())
    }

    pub fn compression_ratio(&self) -> f64 {
        self.0.len() as f64 / self.decompress().map(|s| s.len()).unwrap_or(1) as f64
    }
}

/// Compact metadata for each sequence in the alignment
///
/// Note: this is somewhat like Sequence in io.rs, expect it is designed to be a type more
/// optimized for binary serialization. In particular, the species (src in the lower structure) is
/// now just a u32 index.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AlignedSequence {
    pub species_idx: u32, // Index into species dictionary
    pub chrom_idx: u32,   // Index into chromosome dictionary
    pub start: u32,       // Start position in source sequence
    pub size: u32,        // Size of aligning region
    pub strand: bool,     // false for forward (+), true for reverse (-)
    pub src_size: u32,    // Total size of source sequence
}

// Modified MafBlock to include metadata
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct MafBlock {
    pub score: f32,
    pub sequence_metadata: Vec<AlignedSequence>,
    compressed_text: CompressedText,
    sequence_length: usize,
}

impl MafBlock {
    /// Get the reference alignment's (first alignment) start position.
    pub fn start(&self) -> u32 {
        self.sequence_metadata[0].start
    }

    /// Get the reference alignment's (first alignment) end position.
    pub fn end(&self) -> u32 {
        let ref_alignment = &self.sequence_metadata[0];
        ref_alignment.start + ref_alignment.size
    }
}

#[derive(Debug)]
pub struct MafBlockSlice<'a> {
    bytes: &'a [u8],
    // Cache the coordinates like BedRecordSlice does
    start: u32,
    end: u32,
}

impl Record for MafBlock {
    type Slice<'a> = MafBlockSlice<'a>;

    fn start(&self) -> u32 {
        let ref_seq = &self.sequence_metadata[0];
        ref_seq.start
    }

    fn end(&self) -> u32 {
        let ref_seq = &self.sequence_metadata[0];
        ref_seq.start + ref_seq.size
    }

    fn to_bytes(&self) -> Vec<u8> {
        bincode::serialize(self).expect("Failed to serialize MafBlock")
    }
}

impl<'a> RecordSlice<'a> for MafBlockSlice<'a> {
    type Owned = MafBlock;

    fn start(&self) -> u32 {
        // Just return cached start
        self.start
    }

    fn end(&self) -> u32 {
        // Just return cached end
        self.end
    }

    fn from_bytes(bytes: &'a [u8]) -> Self {
        // We need to deserialize just enough to get coordinates
        // This only runs once when creating the slice
        let block: MafBlock = bincode::deserialize(bytes).expect("Failed to deserialize MafBlock");

        let ref_seq = &block.sequence_metadata[0];
        let start = ref_seq.start;
        let end = start + ref_seq.size;

        Self { bytes, start, end }
    }

    fn to_owned(self) -> Self::Owned {
        // Now we can just deserialize the full block
        bincode::deserialize(self.bytes).expect("Failed to deserialize MafBlock")
    }
}

impl From<MafBlockSlice<'_>> for MafBlock {
    fn from(slice: MafBlockSlice<'_>) -> Self {
        slice.to_owned()
    }
}

impl MafBlock {
    pub fn new(
        score: f32,
        sequences: Vec<(AlignedSequence, String)>,
    ) -> Result<Self, Box<dyn std::error::Error>> {
        if sequences.is_empty() {
            return Err("Cannot create MafBlock with no sequences".into());
        }

        let sequence_length = sequences[0].1.len();

        // Combine all sequences into one string with newlines
        let combined_text = sequences
            .iter()
            .map(|(_, text)| text.as_str())
            .collect::<Vec<_>>()
            .join("\n");

        // Extract just the metadata
        let sequence_metadata = sequences.into_iter().map(|(meta, _)| meta).collect();

        Ok(Self {
            score,
            sequence_metadata,
            compressed_text: CompressedText::new(&combined_text)?,
            sequence_length,
        })
    }

    /// Get the reference aligned sequence (first
    /// in the sequences attribute).
    pub fn get_reference_region(&self, species_dict: &SpeciesDictionary) -> (u32, u32) {
        let ref_seq = self.sequence_metadata.first().unwrap();
        let _ref_species = species_dict.get_species(ref_seq.species_idx);
        (ref_seq.start, ref_seq.start + ref_seq.size)
    }

    // Get a specific sequence by index
    pub fn get_sequence(&self, idx: usize) -> Result<String, Box<dyn std::error::Error>> {
        let text = self.compressed_text.decompress()?;
        let lines: Vec<&str> = text.split('\n').collect();
        if idx >= lines.len() {
            return Err("Sequence index out of bounds".into());
        }
        Ok(lines[idx].to_string())
    }

    // Get all sequences
    pub fn get_sequences(&self) -> Result<Vec<String>, Box<dyn std::error::Error>> {
        let text = self.compressed_text.decompress()?;
        Ok(text.split('\n').map(|s| s.to_string()).collect())
    }

    pub fn calc_stats(
        &self,
        start: Option<u32>,
        end: Option<u32>,
        species_indices: Option<&HashSet<u32>>,
        block_cache: Option<&mut BlockCache>,
    ) -> Option<RegionStats> {
        calc_alignment_block_statistics(self, species_indices, start, end, block_cache)
    }

    pub fn pretty_print_alignments(&self, species_dict: &SpeciesDictionary, color: bool) {
        // Get all sequences at once
        let sequences = match self.get_sequences() {
            Ok(seqs) => seqs,
            Err(_) => return,
        };

        let alignments: Vec<(String, String, u32, bool)> = self
            .sequence_metadata
            .iter()
            .zip(sequences.iter())
            .enumerate()
            .map(|(idx, (meta, text))| {
                let label = &format!("seq_{}", idx);
                let species_name = species_dict.get_species(meta.species_idx).unwrap_or(label);
                (
                    species_name.to_string(),
                    text.to_string(),
                    meta.start,
                    meta.strand,
                )
            })
            .collect();

        if alignments.is_empty() {
            return;
        }

        // Get reference sequence (first sequence)
        let ref_alignment = &alignments[0];
        let reference = &ref_alignment.1;

        // Calculate the maximum identifier length for padding
        let max_id_len = alignments
            .iter()
            .map(|(id, _, _, _)| id.len())
            .max()
            .unwrap_or(0);

        // Print header with sequence positions
        print!("{:width$} ", "", width = max_id_len + 15); // Increased padding for coordinates
        for (i, _) in reference.chars().enumerate() {
            if i % 10 == 0 {
                print!("{:<10}", i);
            }
        }
        println!();

        // Print each sequence with optional color coding
        for (id, sequence, start_pos, is_reverse) in &alignments {
            // Calculate and format coordinates
            let strand = if *is_reverse { "-" } else { "+" };
            let coord_label = format!(
                "{:<10} {:>10} {}",
                id.chars().collect::<String>(),
                start_pos,
                strand
            );

            // Print identifier and coordinates with padding
            print!("{:width$} ", coord_label, width = max_id_len + 15);

            // For the reference sequence, just print it normally
            if id == &alignments[0].0 {
                println!("{}", sequence);
                continue;
            }

            if color {
                // Compare with reference sequence and color-code
                for (ref_byte, query_byte) in
                    reference.as_bytes().iter().zip(sequence.as_bytes().iter())
                {
                    let colored_base = if is_gap(*ref_byte) && is_gap(*query_byte) {
                        (*query_byte as char).to_string().green()
                    } else if is_gap(*ref_byte) || is_gap(*query_byte) {
                        (*query_byte as char).to_string().yellow()
                    } else if compare_bases(*ref_byte, *query_byte) {
                        (*query_byte as char).to_string().green()
                    } else {
                        (*query_byte as char).to_string().red()
                    };
                    print!("{}", colored_base);
                }
            } else {
                print!("{}", sequence);
            }
            println!();
        }
    }

    pub fn format_fasta(
        &self,
        species_dict: &SpeciesDictionary,
        chrom_dict: &ChromDictionary,
    ) -> Result<String, Box<dyn std::error::Error>> {
        let sequences = self.get_sequences()?;
        let mut fasta_entries = Vec::new();

        for (meta, sequence) in self.sequence_metadata.iter().zip(sequences.iter()) {
            
            let species = species_dict
                .get_species(meta.species_idx)
                .unwrap_or("unknown");
            let chrom = chrom_dict
                .get_species(meta.chrom_idx)
                .unwrap_or("unknown");

            let strand = if meta.strand { "-" } else { "+" };

            fasta_entries.push(format!(
                ">{}.{}:{}-{}_{}\n{}",
                species,
                chrom,
                meta.start,
                meta.start + meta.size,
                strand,
                sequence
            ));
        }

        Ok(fasta_entries.join("\n") + "\n")
    }

    /// Write the alignment blocks to a FASTA file.
    pub fn write_fasta(
        &self,
        path: Option<&Path>,
        species_dict: &SpeciesDictionary,
        chrom_dict: &ChromDictionary,
    ) -> Result<(), Box<dyn std::error::Error>> {

        let fasta_string = self.format_fasta(species_dict,chrom_dict)?;

        
        let file = File::create(path.unwrap())?; // if you are sure path is Some
        // Wrap the file in a BGZF writer
        let mut writer = bgzf::io::Writer::new(file);

        // Write data
        writer.write_all(fasta_string.as_bytes())?;

        //let mut writer = OutputStream::new(path).writer()?;
       /* 
        writer.write_all(fasta_string.as_bytes())?;*/

        //writeln!(writer, "{}", fasta_string)?;

        Ok(())
    }

    /// Merge multiple contiguous MafBlocks into one.
    ///
    /// `ordered_species` controls which species appear in the output and in what order
    /// (typically the CLI `--min-species` list, or all species indices from the store).
    /// Every species in `ordered_species` must be present in every block; returns an
    /// error otherwise (caller should have pre-filtered blocks via `check_block`).
    pub fn merge_blocks(
        blocks: &[&MafBlock],
        ordered_species: &[u32],
    ) -> Result<MafBlock, Box<dyn std::error::Error>> {
        if blocks.is_empty() {
            return Err("No blocks to merge".into());
        }

        let mut merged: Vec<(AlignedSequence, String)> = Vec::new();

        for &species_idx in ordered_species {
            let mut concat = String::new();
            let mut base_meta: Option<AlignedSequence> = None;
            let mut total_size: u32 = 0;

            for block in blocks {
                let seqs = block.get_sequences()?;
                let (pos, meta) = block
                    .sequence_metadata
                    .iter()
                    .enumerate()
                    .find(|(_, m)| m.species_idx == species_idx)
                    .ok_or_else(|| {
                        format!("Species idx {} missing in block during merge", species_idx)
                    })?;
                concat.push_str(&seqs[pos]);
                total_size += meta.size;
                if base_meta.is_none() {
                    base_meta = Some(meta.clone());
                }
            }

            let mut final_meta = base_meta.unwrap();
            final_meta.size = total_size;
            merged.push((final_meta, concat));
        }

        MafBlock::new(blocks[0].score, merged)
    }

    /// Split a single MafBlock into sub-blocks of at most `max_size` reference bases each.
    ///
    /// The last sub-block may be smaller than `max_size`. Per-species `start` coordinates
    /// are updated correctly by tracking non-gap counts per species per chunk.
    pub fn split_block(
        block: &MafBlock,
        max_size: u32,
    ) -> Result<Vec<MafBlock>, Box<dyn std::error::Error>> {
        if max_size == 0 {
            return Err("max_size must be > 0".into());
        }

        let sequences = block.get_sequences()?;
        let ref_seq = sequences[0].as_bytes();
        let n_species = sequences.len();

        let mut sub_blocks: Vec<MafBlock> = Vec::new();
        let mut chunk_start_col: usize = 0;
        let mut chunk_ref_count: u32 = 0;
        let mut species_nongap_before: Vec<u32> = vec![0; n_species];
        let mut species_nongap_in: Vec<u32> = vec![0; n_species];

        let emit = |chunk_start: usize,
                    chunk_end: usize,
                    before: &[u32],
                    in_chunk: &[u32]|
         -> Result<MafBlock, Box<dyn std::error::Error>> {
            let mut new_seqs: Vec<(AlignedSequence, String)> = Vec::new();
            for (i, (meta, seq)) in
                block.sequence_metadata.iter().zip(sequences.iter()).enumerate()
            {
                let sub_seq = seq[chunk_start..chunk_end].to_string();
                let mut new_meta = meta.clone();
                new_meta.start = meta.start + before[i];
                new_meta.size = in_chunk[i];
                new_seqs.push((new_meta, sub_seq));
            }
            MafBlock::new(block.score, new_seqs)
        };

        let seq_bytes: Vec<&[u8]> = sequences.iter().map(|s| s.as_bytes()).collect();
        for (col, &ref_byte) in ref_seq.iter().enumerate() {
            for (i, sp_bytes) in seq_bytes.iter().enumerate() {
                if sp_bytes[col] != b'-' {
                    species_nongap_in[i] += 1;
                }
            }

            if ref_byte != b'-' {
                chunk_ref_count += 1;
                if chunk_ref_count == max_size {
                    sub_blocks.push(emit(
                        chunk_start_col,
                        col + 1,
                        &species_nongap_before,
                        &species_nongap_in,
                    )?);
                    for i in 0..n_species {
                        species_nongap_before[i] += species_nongap_in[i];
                        species_nongap_in[i] = 0;
                    }
                    chunk_start_col = col + 1;
                    chunk_ref_count = 0;
                }
            }
        }

        // Last chunk (remainder, size < max_size)
        if chunk_start_col < ref_seq.len() {
            sub_blocks.push(emit(
                chunk_start_col,
                ref_seq.len(),
                &species_nongap_before,
                &species_nongap_in,
            )?);
        }

        Ok(sub_blocks)
    }
}

pub struct BlockCache {
    // Cache key could be (chrom, block_start, block_end)
    cache: LruCache<(u32, u32), Vec<String>>,
    pub hits: usize,
    pub misses: usize,
    total_time_saved: std::time::Duration,
}

impl BlockCache {
    pub fn new(capacity: usize) -> Self {
        Self {
            cache: LruCache::new(NonZeroUsize::new(capacity).unwrap()),
            hits: 0,
            misses: 0,
            total_time_saved: std::time::Duration::new(0, 0),
        }
    }

    pub fn len(&self) -> usize {
        self.cache.len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn get_or_insert(&mut self, block: &MafBlock) -> Result<&Vec<String>, Box<dyn Error>> {
        let key = (block.start(), block.end());

        if self.cache.contains(&key) {
            self.hits += 1;
            Ok(self.cache.get(&key).unwrap())
        } else {
            self.misses += 1;
            let start = Instant::now();
            let sequences = block.get_sequences()?;
            let decompress_time = start.elapsed();
            self.total_time_saved += decompress_time; // Track time we'll save on future hits
            self.cache.put(key, sequences);
            Ok(self.cache.get(&key).unwrap())
        }
    }

    pub fn print_stats(&self) {
        eprintln!("Cache Statistics:");
        eprintln!("  Current size: {}/{}", self.cache.len(), self.cache.cap());
        eprintln!("  Hits: {}", self.hits);
        eprintln!("  Misses: {}", self.misses);
        eprintln!(
            "  Hit rate: {:.1}%",
            (self.hits as f64 / (self.hits + self.misses) as f64) * 100.0
        );
        eprintln!("  Time saved on hits: {:?}", self.total_time_saved);
    }

    pub fn clear(&mut self) {
        // debug!("clearing cache, {} elements.", self.cache.len());
        self.cache.clear();
    }
}

#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord, Debug,clap::ValueEnum)]
pub enum Intersect {
    None,
    IntersectOnly,
    Intersect,
}

/*fn find_gaps(text: &str) -> Vec<usize> {
    text.char_indices() // Iterate over (byte_index, char)
        .filter(|&(_, character)| character == '-')
        .map(|(index, _)| index) // Extract the byte index
        .collect()
}

fn remove_gaps_index(text: &str, indices_to_remove: &[usize]) -> String {

    let remove_set: HashSet<usize> = indices_to_remove.iter().cloned().collect();

    text.char_indices()
        .filter(|&(index, _)| !remove_set.contains(&index))
        .map(|(_, character)| character)
        .collect()
}

fn trim_blocks_to_region_gapless(
    blocks: &[MafBlock],
    start: u32,
    end: u32,
) -> Vec<MafBlock> {
    blocks
        .iter()
        .filter_map(|block| {
            let ref_seq = &block.sequence_metadata[0];
            let block_start = ref_seq.start;
            let block_end = block_start + ref_seq.size;

            if end <= block_start || start >= block_end {
                return None;
            }

            let sequences: Vec<String> = block
                .get_sequences()
                .expect("error with MafBlock.get_sequences()");

            let overlap_start = start.max(block_start);
            let overlap_end = end.min(block_end);

            let start_offset = (overlap_start - block_start) as usize;
            let length = (overlap_end - overlap_start) as usize;

            let non_gap_span = sequences[0]
                .chars()
                .skip(start_offset)
                .scan(0usize, |cum_ungapped, ch| {
                    if !is_gap(ch as u8) {
                        *cum_ungapped += 1;
                    }
                    if *cum_ungapped > length {
                        None
                    } else {
                        Some(ch)
                    }
                })
                .count();

            let gaps = find_gaps(&sequences[0][start_offset..start_offset + non_gap_span]);

            let mut trimmed_sequences = Vec::new();
            for (meta, seq) in block.sequence_metadata.iter().zip(sequences.iter()) {
                let slice = &seq[start_offset..start_offset + non_gap_span];
                let trimmed_text = remove_gaps_index(slice, &gaps);

                let new_size = trimmed_text.len() as u32;

                let new_meta = AlignedSequence {
                    species_idx: meta.species_idx,
                    chrom_idx: meta.chrom_idx,
                    start: overlap_start,
                    size: new_size,
                    strand: meta.strand,
                    src_size: meta.src_size,
                };

                trimmed_sequences.push((new_meta, trimmed_text));
            }

            MafBlock::new(block.score, trimmed_sequences).ok()
        })
        .collect()
}*/


fn is_gap_byte(b: u8) -> bool {
    b == b'-'
}

/// Trim MAF blocks to a reference region [start, end), keeping only reference non-gap columns
fn trim_blocks_to_region_gapless(blocks: &[MafBlock], start: u32, end: u32) -> Vec<MafBlock> {
    blocks
        .iter()
        .filter_map(|block| {
            let ref_meta = &block.sequence_metadata[0];
            let block_start = ref_meta.start;
            let block_end = block_start + ref_meta.size;

            // Skip blocks completely outside the region
            if end <= block_start || start >= block_end {
                return None;
            }

            let sequences: Vec<String> = block
                .get_sequences()
                .expect("error with MafBlock.get_sequences()");

            let ref_seq_bytes = sequences[0].as_bytes();

            // Compute overlap coordinates
            let overlap_start = start.max(block_start);
            let overlap_end = end.min(block_end);

            // Step 1: find the byte indices of reference non-gap bases within the overlap
            let mut non_gap_indices = Vec::new();
            let mut ref_pos = block_start;

            for (i, &b) in ref_seq_bytes.iter().enumerate() {
                if ref_pos >= overlap_end {
                    break;
                }

                if !is_gap_byte(b) {
                    if ref_pos >= overlap_start {
                        non_gap_indices.push(i);
                    }
                    ref_pos += 1;
                }
            }

            // If no columns remain, skip this block
            if non_gap_indices.is_empty() {
                return None;
            }

            // Step 2: trim all sequences at the reference non-gap indices
            let mut trimmed_sequences = Vec::new();
            for (meta, seq) in block.sequence_metadata.iter().zip(sequences.iter()) {
                let seq_bytes = seq.as_bytes();
                let trimmed_text: String = non_gap_indices
                    .iter()
                    .map(|&i| seq_bytes[i] as char)
                    .collect();

                let new_size = trimmed_text.len() as u32;

                let new_meta = AlignedSequence {
                    species_idx: meta.species_idx,
                    chrom_idx: meta.chrom_idx,
                    start: if meta.species_idx == 0 { overlap_start } else { meta.start },
                    size: new_size,
                    strand: meta.strand,
                    src_size: meta.src_size,
                };

                trimmed_sequences.push((new_meta, trimmed_text));
            }

            MafBlock::new(block.score, trimmed_sequences).ok()
        })
        .collect()
}
fn trim_blocks_to_region(
    blocks: &[MafBlock],
    start: u32,
    end: u32,
) -> Vec<MafBlock> {
    blocks
        .iter()
        .filter_map(|block| {
            let ref_seq = &block.sequence_metadata[0];
            let block_start = ref_seq.start;
            let block_end = block_start + ref_seq.size;

            // no overlap
            if end <= block_start || start >= block_end {
                return None;
            }

            let overlap_start = start.max(block_start);
            let overlap_end = end.min(block_end);

            // NOTE: this assumes (overlap_start - block_start) is a valid alignment offset
            // (it is not if ref has gaps; but you asked to keep current behavior)
            let start_offset = (overlap_start - block_start) as usize;
            let length = (overlap_end - overlap_start) as usize;

            let sequences = block
                .get_sequences()
                .expect("error with MafBlock.get_sequences()");

            let mut trimmed_sequences = Vec::new();
            for (meta, seq) in block.sequence_metadata.iter().zip(sequences.iter()) {
                let trimmed_text = &seq[start_offset..start_offset + length];

                let new_size = trimmed_text
                    .chars()
                    .filter(|&c| !is_gap(c as u8))
                    .count() as u32;

                let new_meta = AlignedSequence {
                    species_idx: meta.species_idx,
                    chrom_idx: meta.chrom_idx,
                    start: overlap_start,
                    size: new_size,
                    strand: meta.strand,
                    src_size: meta.src_size,
                };

                trimmed_sequences.push((new_meta, trimmed_text.to_string()));
            }

            MafBlock::new(block.score, trimmed_sequences).ok()
        })
        .collect()
}


pub fn query_alignments_with_store(
    store: &mut GenomicDataStore<MafBlock>,
    chrom: &str,
    start: u32,
    end: u32,
    trim: Intersect,
) -> Result<Vec<MafBlock>, Box<dyn std::error::Error>> {
    let total_time = Instant::now();

    let raw: &[MafBlock] = store.get_overlapping(chrom, start, end)?;

    let blocks = match trim {
        Intersect::None => raw.to_vec(), // requires MafBlock: Clone
        Intersect::IntersectOnly => trim_blocks_to_region(raw, start, end),
        Intersect::Intersect => trim_blocks_to_region_gapless(raw, start, end),
    };


    let query_time = total_time.elapsed();

    info!(
        "Query elapsed {:?}, {} overlapping alignment blocks found. Total *query* region length: {}",
        query_time,
        blocks.len(), end - start + 1);

    Ok(blocks)
}

pub fn query_snp_index(
    block: &MafBlock,
    cache: &mut BlockCache,
    pos: u32,
) -> Result<usize, Box<dyn std::error::Error>> {
    let sequences = cache.get_or_insert(block)?;
    let ref_seq = &sequences[0];
    let ref_meta = &block.sequence_metadata[0];
    let mut genomic_pos = ref_meta.start;
    for (col_idx, ch) in ref_seq.chars().enumerate() {
        if ch != '-' {
            if genomic_pos == pos {
                return Ok(col_idx);
            }
            genomic_pos += 1;
        }
    }
    Err(format!("Position {} not found in block {}:{}-{}", pos, ref_meta.start, ref_meta.start, ref_meta.start + ref_meta.size).into())
}


/*fn trim_blocks_to_region(
    blocks: &[MafBlock],
    start: u32,
    end: u32,
) -> Vec<MafBlock> {
    blocks
        .iter()
        .filter_map(|block| {
            let ref_seq = &block.sequence_metadata[0];
            let block_start = ref_seq.start;
            let block_end = block_start + ref_seq.size;

            // no overlap
            if end <= block_start || start >= block_end {
                return None;
            }

            let overlap_start = start.max(block_start);
            let overlap_end = end.min(block_end);

            // NOTE: this assumes (overlap_start - block_start) is a valid alignment offset
            // (it is not if ref has gaps; but you asked to keep current behavior)
            let start_offset = (overlap_start - block_start) as usize;
            let length = (overlap_end - overlap_start) as usize;

            let sequences = block
                .get_sequences()
                .expect("error with MafBlock.get_sequences()");

            let mut trimmed_sequences = Vec::new();
            for (meta, seq) in block.sequence_metadata.iter().zip(sequences.iter()) {
                let trimmed_text = &seq[start_offset..start_offset + length];

                let new_size = trimmed_text
                    .chars()
                    .filter(|&c| !is_gap(c as u8))
                    .count() as u32;

                let new_meta = AlignedSequence {
                    species_idx: meta.species_idx,
                    chrom_idx: meta.chrom_idx,
                    start: overlap_start,
                    size: new_size,
                    strand: meta.strand,
                    src_size: meta.src_size,
                };

                trimmed_sequences.push((new_meta, trimmed_text.to_string()));
            }

            MafBlock::new(block.score, trimmed_sequences).ok()
        })
        .collect()
}*/

/*pub fn query_alignments_gapless(
    data_dir: &Path,
    chrom: &str,
    start: u32,
    end: u32,
    intersect_only: bool,
) -> Result<(Vec<MafBlock>, SpeciesDictionary), Box<dyn std::error::Error>> {
    let total_time = Instant::now();
    let mut store = GenomicDataStore::<MafBlock>::open(data_dir, None)?;
    //let mut raw_blocks: Vec<MafBlock> = store.get_overlapping(chrom, start, end)?.to_vec();
    let query_time = total_time.elapsed();

    // Get the store's metadata for species names
    /*let species_dict: SpeciesDictionary = store
        .metadata()
        .expect("Internal error: no species metadata found.");*/
    let stored_meta: StoreMetadata = store.metadata().expect("Invalid metadata.");
    let species_dict = stored_meta.species;
    //let chrom_dict   = stored_meta.chroms;

    let raw_blocks: Vec<MafBlock> = store.get_overlapping(chrom, start, end)?.to_vec();

    let blocks = if intersect_only {
        trim_blocks_to_region(raw_blocks, start, end)
    } else {
        raw_blocks
    };

    info!(
        "Query elapsed {:?}, {} overlapping alignment blocks found.",
        query_time,
        blocks.len(),
    );
    info!("total *query* region length: {}", end - start + 1);
    Ok((blocks, species_dict.clone()))
}
*/
/*pub fn query_alignments_dead(
    data_dir: &Path,
    chrom: &str,
    start: u32,
    end: u32,
    intersect_only: bool,
) -> Result<(Vec<MafBlock>, SpeciesDictionary), Box<dyn std::error::Error>> {
    let total_time = Instant::now();
    let mut store = GenomicDataStore::<MafBlock>::open(data_dir, None)?;
    let mut blocks: Vec<MafBlock> = store.get_overlapping(chrom, start, end)?.to_vec();
    let query_time = total_time.elapsed();

    // Get the store's metadata for species names
    let species_dict: SpeciesDictionary = store
        .metadata()
        .expect("Internal error: no species metadata found.");

    if intersect_only {
        // Modify each block to only contain the intersecting region
        blocks = blocks
            .into_iter()
            .filter_map(|block| {
                let ref_seq = &block.sequence_metadata[0];
                let block_start = ref_seq.start;
                let block_end = block_start + ref_seq.size;

                // Check if there's any overlap
                if end <= block_start || start >= block_end {
                    return None;
                }

                // Calculate overlap region
                let overlap_start = start.max(block_start);
                let overlap_end = end.min(block_end);

                // Calculate offset and length in the alignment
                let start_offset = (overlap_start - block_start) as usize;
                let length = (overlap_end - overlap_start) as usize;

                // Get the sequences
                let sequences = block
                    .get_sequences()
                    .expect("error with MafBlock.get_sequences()");

                // Trim each sequence to just the overlapping region
                let mut trimmed_sequences = Vec::new();
                for (meta, seq) in block.sequence_metadata.iter().zip(sequences.iter()) {
                    let trimmed_text = &seq[start_offset..start_offset + length];

                    // Calculate new size based on non-gap characters
                    let new_size =
                        trimmed_text.chars().filter(|&c| !is_gap(c as u8)).count() as u32;

                    let new_meta = AlignedSequence {
                        species_idx: meta.species_idx,
                        start: overlap_start,
                        size: new_size,
                        strand: meta.strand,
                        src_size: meta.src_size,
                    };

                    trimmed_sequences.push((new_meta, trimmed_text.to_string()));
                }

                // Create new block with trimmed sequences
                MafBlock::new(block.score, trimmed_sequences).ok()
            })
            .collect();
    }

    info!(
        "Query elapsed {:?}, {} overlapping alignment blocks found.",
        query_time,
        blocks.len(),
    );
    info!("total *query* region length: {}", end - start + 1);
    Ok((blocks, species_dict.clone()))
}
*/

pub fn calc_block_statistics(
    stats: &RegionStats,
    species_dict: &SpeciesDictionary,
    focal_species: Option<&str>,
) -> Result<DataFrame, Box<dyn std::error::Error>> {
    // Create vectors to store data for DataFrame
    let mut species1 = Vec::new();
    let mut species2 = Vec::new();
    let mut subst_rates = Vec::new();
    let mut gap_rates = Vec::new();
    let mut num_subst = Vec::new();
    let mut num_single_gaps = Vec::new();
    let mut num_double_gaps = Vec::new();
    let mut valid_positions = Vec::new();
    let mut total_positions = Vec::new();

    // Collect data for each species pair
    for ((sp1_idx, sp2_idx), pair_stats) in &stats.pairwise_stats {
        let sp1_name = species_dict.get_species(*sp1_idx).unwrap_or("unknown");
        let sp2_name = species_dict.get_species(*sp2_idx).unwrap_or("unknown");

        if let Some(focal) = focal_species {
            if sp1_name != focal && sp2_name != focal {
                continue;
            }
        }

        species1.push(sp1_name.to_string());
        species2.push(sp2_name.to_string());
        subst_rates.push(pair_stats.substitution_rate() * 100.0);
        gap_rates.push(pair_stats.gap_rate() * 100.0);
        num_subst.push(pair_stats.substitutions);
        num_single_gaps.push(pair_stats.single_gaps);
        num_double_gaps.push(pair_stats.double_gaps);
        valid_positions.push(pair_stats.valid_positions());
        total_positions.push(pair_stats.total_positions);
    }

    // Create DataFrame using df! macro
    let mut df = df! {
        "Species 1" => &species1,
        "Species 2" => &species2,
        "Substitution Rate %" => &subst_rates,
        "Gap Rate %" => &gap_rates,
        "Num Substitutions" => &num_subst,
        "Num Single Gaps" => &num_single_gaps,
        "Num Double Gaps" => &num_double_gaps,
        "Valid Positions" => &valid_positions,
        "Total Positions" => &total_positions,
    }?;

    // Sort by substitution rate (descending)
    df = df
        .lazy()
        .sort_by_exprs(
            vec![col("Substitution Rate %")],
            SortMultipleOptions::default(),
        )
        .collect()?;

    Ok(df)
}

pub fn print_block_statistics(df: &DataFrame, block_idx: usize) {
    println!("Block {} Statistics:", block_idx);
    unsafe {
        if std::env::var("POLARS_FMT_MAX_COLS").is_err() {
            std::env::set_var("POLARS_FMT_MAX_COLS", "-1");
        }
        if std::env::var("POLARS_FMT_MAX_ROWS").is_err() {
            std::env::set_var("POLARS_FMT_MAX_ROWS", "-1");
        }
    }
    // Print formatted table
    println!("\nAlignment Statistics (sorted by substitution rate):");
    println!("{}", df);
}

pub fn print_alignments(blocks: Vec<MafBlock>, species_dict: &SpeciesDictionary, color: bool) {
    let has_blocks = !blocks.is_empty();
    for (i, block) in blocks.into_iter().enumerate() {
        println!("[block {} | score {}]", i, block.score);
        block.pretty_print_alignments(species_dict, color);
    }
    if has_blocks {
        // Print legend
        println!("\nLegend:");
        println!("{} Match", "A".green());
        println!("{} Mismatch", "A".red());
        println!("{} Indel", "-".yellow());
        println!(
            "Coordinates shown as: species start_position [strand] (positions 0-based indexing)"
        );
    }
}


// NOTE this seems to still have a bug -- it is
// a bit of an underestimate
pub fn estimate_total_records(
    path: &std::path::Path,
    comment_char: Option<u8>,
) -> Result<u64, Box<dyn std::error::Error>> {
    // Get total compressed size upfront
    let total_size = std::fs::metadata(path)?.len();

    let input_stream = InputStream::new(path);
    let mut reader = input_stream.buffered_reader()?;
    let mut compressed_pos = 0;
    let mut valid_lines = 0;
    let mut line_buffer = Vec::new();
    let sample_size = 100_000;

    // Sample first 10k valid lines
    while valid_lines < sample_size {
        line_buffer.clear();
        let bytes_read = reader.read_until(b'\n', &mut line_buffer)?;
        if bytes_read == 0 {
            // Hit EOF - return actual count
            return Ok(valid_lines);
        }

        // Track position in decompressed stream
        compressed_pos += bytes_read;

        // Skip comment lines
        if let Some(comment) = comment_char {
            if !line_buffer.is_empty() && line_buffer[0] == comment {
                continue;
            }
        }
        valid_lines += 1;
    }

    // At this point we have:
    // - Read compressed_pos bytes to get valid_lines
    // - Total file size is total_size
    // Use ratio to estimate total records
    let records_per_byte = valid_lines as f64 / compressed_pos as f64;
    let estimated = (records_per_byte * total_size as f64) as u64;

    let buffer = 2.7; // Major fudge factor to fix bad estimate
                      // TODO
    let estimated = estimated as f64 * buffer;

    Ok(estimated as u64)
}

pub fn stats_command_range(
    seqname: &str,
    start: u32,
    end: u32,
    output: Option<&Path>,
    species: HashSet<String>,
    data_dir: &Path,
    include_rates: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    let total_time = Instant::now();

    // Setup output
    let output_file = OutputStream::new(output);
    let mut stats_writer = AlignmentStatistics::new(output_file, species.clone(), include_rates)?;

    // Open store and get species dictionary
    let mut store = GenomicDataStore::<MafBlock>::open(data_dir, None)?;
    let stored_meta: StoreMetadata = store.metadata().expect("Invalid metadata.");
    let species_dict = stored_meta.species;

    // Convert species names to indices
    let species_indices: HashSet<u32> = species
        .iter()
        .filter_map(|name| species_dict.species_to_index.get(name).copied())
        .collect();

    // Get all overlapping blocks for the single range
    let blocks: &[MafBlock] = store.get_overlapping(seqname, start, end)?;

    info!(
        "Found {} blocks in range {}:{}-{}",
        blocks.len(),
        seqname,
        start,
        end
    );

    // Process each block
    for block in blocks {
        if let Some(mut block_stats) =
            block.calc_stats(Some(start), Some(end), Some(&species_indices), None)
        {
            block_stats.chrom = seqname.to_string();
            stats_writer.write_stats(&block_stats, &species_dict, block)?;
        }
    }

    info!("Total elapsed {:?}", total_time.elapsed());
    Ok(())
}

pub fn stats_command_ranges(
    ranges_file: &Path,
    output: Option<&Path>,
    species: HashSet<String>,
    data_dir: &Path,
    include_rates: bool,
    has_header: bool,
    cache: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    let total_time = Instant::now();

    // Setup progress bar
    info!("Starting estimation of total records...");
    let estimated_records = estimate_total_records(ranges_file, Some(b'#'))?;
    info!("Estimated number of total ranges: {}", estimated_records);
    // let estimated_records = 500_000;
    let progress = ProgressBar::new(estimated_records as u64).with_style(
        ProgressStyle::default_bar()
        .template("{spinner:.green} [{elapsed_precise}] {bar:40.cyan/blue}⟩ {pos}/{len} ({percent}%) [{eta_precise}] Cache[{msg}] ({per_sec})")?
        .progress_chars("=> ")
        );

    // Setup input/output
    // Use InputStream to handle compressed in put.
    let input_stream = InputStream::new(ranges_file);
    let stream = input_stream.reader()?;

    // Box the BufReader directly as a Read trait object
    let boxed_reader: Box<dyn Read> = Box::new(stream);

    let mut reader = ReaderBuilder::new()
        .comment(Some(b'#'))
        .delimiter(b'\t')
        .has_headers(false)
        .from_reader(boxed_reader);

    let output_file = OutputStream::new(output);
    let mut stats_writer = AlignmentStatistics::new(output_file, species.clone(), include_rates)?;

    // Open store and get species dictionary
    let start_time = Instant::now();
    let mut store = GenomicDataStore::<MafBlock>::open(data_dir, None)?;
    let stored_meta: StoreMetadata = store.metadata().expect("Invalid metadata.");
    let species_dict = stored_meta.species;
    info!("Index and metadata loaded {:?}", start_time.elapsed());

    // Convert species names to indices
    let species_indices: HashSet<u32> = species
        .iter()
        .filter_map(|name| species_dict.species_to_index.get(name).copied())
        .collect();

    // Add cache with reasonable size (e.g. 1000 blocks)
    let mut block_cache = None;
    let mut block_chrom: Option<String>;
    if cache {
        block_cache = Some(BlockCache::new(1000));
        block_chrom = None;
    } else {
        block_chrom = None;
    }

    let mut total_blocks = 0;

    // Process each range from the file
    for (i, result) in reader.records().enumerate() {
        if i == 0 && has_header {
            // skip header -- back compatibility with data that
            // I forgot to put # on.
            continue;
        }

        let record = result?;
        let chrom = record.get(0).ok_or("Missing chromosome")?;
        if cache {
            if let Some(ref mut cached_chrom) = block_chrom {
                // check if we can clear buffer
                if cached_chrom != chrom {
                    // we need to clear buffer and update chrom.
                    // dbg!("new chrom = {}, old chrom = {}", cached_chrom, chrom);
                    block_chrom = Some(chrom.to_string());
                    if let Some(cache) = block_cache.as_mut() {
                        cache.clear();
                    }
                }
            } else {
                // no chrom set, first entry
                block_chrom = Some(chrom.to_string());
            };
        }

        // block_cache.print_stats();

        let start = record
            .get(1)
            .ok_or("Missing start coordinate")
            .map_err(|e| format!("Invalid start coordinate (erorr kind: {}). Maybe you meant to use --has-header?", e))?
            .parse()?;
        let end: u32 = record
            .get(2)
            .ok_or("Missing end coordinate")
            .map_err(|e| {
                format!(
                    "Invalid end coordinate (erorr kind: {}). Maybe you meant to use --has-header?",
                    e
                )
            })?
            .parse()?;

        // Get overlapping blocks
        let blocks: &[MafBlock] = store.get_overlapping(chrom, start, end)?;
        total_blocks += blocks.len();

        // Process each block: (1) calc statistics (2) write.
        for block in blocks {
            if let Some(mut block_stats) = block.calc_stats(
                Some(start),
                Some(end),
                Some(&species_indices),
                block_cache.as_mut(),
            ) {
                block_stats.chrom = chrom.to_string();
                stats_writer.write_stats(&block_stats, &species_dict, block)?;
            }
        }

        // Then in your loop, update message with cache stats
        if i % 1000 == 0 {
            // Maybe update less frequently
            if let Some(cache) = block_cache.as_ref() {
                let hit_rate = cache.hits as f64 / (cache.hits + cache.misses) as f64;
                progress.set_message(format!(
                    "hits={} misses={} rate={:.1}%",
                    cache.hits,
                    cache.misses,
                    hit_rate * 100.0
                ));
            }
            progress.set_position(i as u64);
        }
    }

    progress.finish_with_message(format!(
        "Processing complete. Found {} total blocks",
        total_blocks
    ));
    info!("Total elapsed {:?}", total_time.elapsed());
    Ok(())
}

/// Helper function to convert a block from MAF format to binary format
fn convert_maf_block_to_binary(
    block: &crate::io::AlignmentBlock,
    store: &mut GenomicDataStore<MafBlock>,
    species_dict: &mut SpeciesDictionary,
    chrom_dict: &mut ChromDictionary,
    min_length: u64,
    compression_stats: &mut Option<&mut CompressionStats>,
) -> Result<(), Box<dyn Error>> {
    if block.sequences[0].size < min_length {
        return Ok(());
    }

    let ref_seq = &block.sequences[0];
    let chr = ref_seq.src.split('.').nth(1).ok_or("Invalid ref name")?;

    // Convert sequences to metadata + alignment strings pairs
    let mut sequences = Vec::new();

    for seq in &block.sequences {
        let species = seq.src.split('.').next().unwrap_or("unknown").to_string();
        let chrom = seq.src.splitn(2, '.').nth(1).unwrap_or("unknown").to_string();
        let species_idx = species_dict.get_or_insert(species);
        let chrom_idx = chrom_dict.get_or_insert(chrom);

        sequences.push((
            AlignedSequence {
                species_idx,
                chrom_idx,
                start: seq.start as u32,
                size: seq.size as u32,
                strand: matches!(seq.strand, Strand::Reverse),
                src_size: seq.src_size as u32,
            },
            seq.text.clone(),
        ));
    }

    let score = block.score.unwrap_or(0.0) as f32;
    let record = MafBlock::new(score, sequences)?;

    // Sample compression ratio if requested
    if let Some(stats) = compression_stats {
        stats.add_ratio(record.compressed_text.compression_ratio());
    }

    store.add_record(chr, &record)?;

    Ok(())
}

/// Stores compression statistics for reporting
struct CompressionStats {
    ratios: Vec<f64>,
    sample_size: usize,
    max_samples: usize,
}

impl CompressionStats {
    fn new(max_samples: usize) -> Self {
        Self {
            ratios: Vec::with_capacity(max_samples),
            sample_size: 0,
            max_samples,
        }
    }

    fn add_ratio(&mut self, ratio: f64) {
        if self.sample_size < self.max_samples {
            self.ratios.push(ratio);
            self.sample_size += 1;
        }
    }

    fn report(&self) {
        if self.ratios.is_empty() {
            info!("No compression ratios collected");
            return;
        }

        let sum: f64 = self.ratios.iter().sum();
        let avg = sum / self.ratios.len() as f64;
        let min = self.ratios.iter().fold(f64::INFINITY, |a, &b| a.min(b));
        let max = self.ratios.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b));

        info!(
            "Compression Statistics (sample size: {}):",
            self.sample_size
        );
        info!("  Average ratio: {:.2}%", avg * 100.0);
        info!("  Min ratio: {:.2}%", min * 100.0);
        info!("  Max ratio: {:.2}%", max * 100.0);
    }
}

/// Helper function to initialize the store and metadata
fn init_store(output_dir: &Path) -> Result<GenomicDataStore<MafBlock>, Box<dyn Error>> {
    let store = GenomicDataStore::<MafBlock>::create(output_dir, None)?;
    Ok(store)
}

/// Helper function to process a single MAF file
fn process_maf_file(
    input: &Path,
    store: &mut GenomicDataStore<MafBlock>,
    species_dict: &mut SpeciesDictionary,
    chrom_dict: &mut ChromDictionary,
    min_length: u64,
    progress: Option<&ProgressBar>,
    compression_stats: &mut Option<&mut CompressionStats>,
) -> Result<(), Box<dyn Error>> {
    let mut maf = MafReader::from_file(input)?;
    let _header = maf.read_header()?;

    while let Some(block) = maf.next_block()? {
        convert_maf_block_to_binary(&block, store, species_dict, chrom_dict, min_length, compression_stats)?;
    }

    if let Some(pb) = progress {
        pb.inc(1);
    }

    Ok(())
}

/// Convert a single MAF file to binary format
pub fn convert_to_binary(
    input: &Path,
    output_dir: &Path,
    min_length: u64,
) -> Result<(), Box<dyn Error>> {
    let total_time = Instant::now();

    let mut store = init_store(output_dir)?;
    let mut compression_stats = CompressionStats::new(1000); // Sample up to 1000 blocks

    // Create a mapping between species names and indices
    let mut species_dict = SpeciesDictionary::new();
    let mut chrom_dict = ChromDictionary::new();

    process_maf_file(
        input,
        &mut store,
        &mut species_dict,
        &mut chrom_dict,
        min_length,
        None,
        &mut Some(&mut compression_stats),
    )?;
    store.finalize_with_metadata(&StoreMetadata { species: species_dict, chroms: chrom_dict })?;

    compression_stats.report();
    compression_stats.report();
    info!("Total elapsed {:?}", total_time.elapsed());
    Ok(())
}

/// Convert multiple MAF files matching a glob pattern to binary format
pub fn convert_to_binary_glob(
    input_pattern: &str,
    output_dir: &Path,
    min_length: u64,
) -> Result<(), Box<dyn Error>> {
    let total_time = Instant::now();

    // Collect and sort input files
    let mut input_files: Vec<PathBuf> = glob(input_pattern)?.filter_map(Result::ok).collect();

    if input_files.is_empty() {
        warn!("No files found matching pattern: {}", input_pattern);
        return Ok(());
    }

    input_files.sort();
    info!("Found {} files to process", input_files.len());

    // Setup progress tracking
    let progress = ProgressBar::new(input_files.len() as u64);
    progress.set_style(
        ProgressStyle::default_bar()
            .template(
                "{spinner:.green} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} ({msg})",
            )?
            .progress_chars("=>-"),
    );

    // Initialize store
    let mut store = init_store(output_dir)?;
    let mut compression_stats = CompressionStats::new(1000); // Sample up to 1000 blocks

    // Create a mapping between species names and indices
    // TODO this will be a problem if we make downstream stuff parallel.
    let mut species_dict = SpeciesDictionary::new();
    let mut chrom_dict = ChromDictionary::new();

    // Process each file
    for input_file in input_files {
        let file_name = input_file
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("unknown");
        progress.set_message(format!("Processing {}", file_name));

        process_maf_file(
            &input_file,
            &mut store,
            &mut species_dict,
            &mut chrom_dict,
            min_length,
            Some(&progress),
            &mut Some(&mut compression_stats),
        )?;
    }

    // Finalize and cleanup
    progress.finish_with_message("Processing complete");
    store.finalize_with_metadata(&StoreMetadata { species: species_dict, chroms: chrom_dict })?;

    info!("Total elapsed {:?}", total_time.elapsed());
    Ok(())
}
