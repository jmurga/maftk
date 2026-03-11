// main.rs
use clap::Parser;
use hgindex::BinningIndex;
use maftk::binary::{BlockCache, ChromDictionary, MafBlock, SpeciesDictionary, StoreMetadata};
use maftk::binary::{
<<<<<<< Updated upstream
    calc_block_statistics, convert_to_binary, convert_to_binary_glob, print_alignments,
    print_block_statistics, query_alignments,
};
use maftk::binary::{stats_command_range, stats_command_ranges};
use maftk::io::{MafReader, OutputStream};
use polars::io::csv::write::CsvWriter;
=======
    Intersect, calc_block_statistics, convert_to_binary, convert_to_binary_glob, print_alignments,
    print_block_statistics, query_alignments_with_store, query_snp_index, stats_command_range,
    stats_command_ranges,
};
use maftk::io::{InputStream, MafReader, OutputStream};
use maftk::polarize::{
    Base, CollectedData, ConfigKey, ConfigRow, PolarizationMethod, PosKey, base_to_counts,
    base_to_index, base_to_states, fit_substitution_model, fit_usfs_minor_count,
    parsimony_ancestral, posterior_ancestral_per_site,
};

>>>>>>> Stashed changes
use polars::io::SerWriter;
use polars::io::csv::write::CsvWriter;
use std::collections::{HashMap, HashSet};
use std::fs::create_dir_all;
<<<<<<< Updated upstream
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use tracing::warn;
=======
use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use tracing::{info, warn};

use csv::ReaderBuilder;

use hgindex::GenomicDataStore;
use std::time::Instant;

use noodles_vcf as vcf;
use noodles_vcf::variant::io::Write as VariantWriter;
use vcf::variant::record::AlternateBases;
use vcf::variant::record::info::field::Value;
use vcf::variant::record::info::field::value::Array;

use rand::Rng;
use rand::rng;
use smallvec::SmallVec;

//################
>>>>>>> Stashed changes

#[derive(Parser)]
#[command(name = "maftools")]
#[command(about = "Tools for working with Multiple Alignment Format (MAF) files")]
struct Cli {
    /// The verbosity level: ("info", "debug", "warn", or "error")
    #[arg(short, long, default_value = "info")]
    verbosity: String,

    #[command(subcommand)]
    command: Commands,
}

#[derive(Parser)]
enum Commands {
    /// Split a MAF file into chunks by region
    Split {
        /// Input MAF file
        #[arg(value_name = "input.maf")]
        input: PathBuf,

        /// Output directory for split MAF files
        #[arg(short, long, default_value = "split_mafs")]
        output_dir: PathBuf,

        /// Minimum length of alignment block to include (default: 0)
        #[arg(short, long, default_value = "0")]
        min_length: u64,
    },
    /// Convert MAF to binary format with index
    Binary {
        /// Input MAF file, or multiple MAF files with glob (e.g. "mafs/chr*.maf")
        /// Files can be gzipped.
        #[arg(value_name = "input.maf")]
        input: String,

        /// Output directory
        #[arg(short, long, default_value = "maf.mmdb")]
        output_dir: PathBuf,

        /// Minimum length of alignment block to include
        #[arg(short, long, default_value = "0")]
        min_length: u64,
    },
    /// Get alignments at a specific position or region, and either write to a directory (one FASTA
    /// file per alignment) or print alignments.
    Query {
        /// Single genomic region in format chr:start-end (1-based coordinates)
        #[arg(value_name = "chr17:7661779-7687538")]
        region: String,

        /// Directory containing binary MAF files
        #[arg(short, long, default_value = "maf.mmdb")]
        data_dir: PathBuf,

        /// Optional directory to output FASTA files or TSV block statistics files
        /// for all overlapping alignment regions.
        #[arg(short, long)]
        output_dir: Option<PathBuf>,

        /// Don't color
        #[arg(short, long)]
        no_color: bool,

        /// Only consider intersecting region only (i.e. inner join,
        /// rather than the default right outer join).
<<<<<<< Updated upstream
        #[arg(short, long)]
        intersect_only: bool,

=======
        #[arg(long, value_enum)]
        trimming: Option<Intersect>,

        /// Minimum reference-sequence size (bp) for a block or merged group to be written.
        #[arg(short, long)]
        min_size: Option<u32>,

        /// Comma-separated list of required species (e.g. "sp1,sp2,sp3").
        /// Blocks missing any listed species are excluded from merging.
        /// Without this flag, all blocks are accepted and output species are
        /// the intersection common to all blocks in a merged run.
        /// Only valid with --merge.
        #[arg(long, requires = "merge")]
        min_species: Option<String>,

        /// Maximum reference-sequence size (bp) per output FASTA block.
        /// Contiguous runs exceeding this are split at the boundary;
        /// a single block exceeding this limit is split into N sub-blocks.
        /// Only valid with --merge.
        #[arg(long, requires = "merge")]
        max_size: Option<u32>,

        /// Merge contiguous alignment blocks into a single multi-FASTA per run.
        /// Without this flag, each block matching the region is written separately
        /// (deduplicated across BED rows). Requires --output-dir.
        #[arg(long, requires = "output_dir", conflicts_with = "stats")]
        merge: bool,

>>>>>>> Stashed changes
        /// Output (if --output-dir set) or print statistics of alignments only
        /// (not actual alignments). Cannot be combined with --merge.
        #[arg(short, long, conflicts_with = "merge")]
        stats: bool,

        /// Show all pairwise statistics, not just against the reference species.
        /// Only valid with --stats.
        #[arg(short, long, requires = "stats")]
        all_pairwise: bool,
    },
    /// Calculate an alignment statistics table for all alignments
    /// in the supplied BED file. Note that each entry is from
    /// *one* block; merging blocks will not automatically be combined,
    /// since this can be done downstream on the default output (counts only
    /// data, e.g. without --include-rates). Do not merge rates in post-processsing
    /// with --include-rates unless you know how to do this correctly.
    Stats {
        /// Single genomic region in format chr:start-end (1-based coordinates)
        #[arg(
            value_name = "chr17:7661779-7687538",
            required_unless_present_any = ["regions"],
            conflicts_with_all = ["regions"]
        )]
        region: Option<String>,

        /// Input BED file for batch region queries
        #[arg(
            long,
            value_name = "regions.bed",
            required_unless_present_any = ["region"],
            conflicts_with_all = ["region"]
        )]
        regions: Option<PathBuf>,

        /// Output TSV file
        #[arg(short, long, value_name = "output.tsv.gz")]
        output: Option<PathBuf>,

        /// Comma-separated list of species.
        #[arg(short, long, value_name = "hg38,panTro4,ponAbe2")]
        species: String,

        /// Directory containing binary MAF files
        #[arg(short, long, default_value = "maf.mmdb")]
        data_dir: PathBuf,

        /// Whether to include rates.
        #[arg(long)]
        include_rates: bool,

        /// Whether to skip first line (e.g. if it's a header that
        /// doesn't start with '#'.
        #[arg(long)]
        has_header: bool,

        /// Whether to disnable LRU cache of uncompressed sequences.
        #[arg(long)]
        dont_cache: bool,
    },
<<<<<<< Updated upstream

=======
    /// Polarize a VCF querying outgroup alleles from MAF file using est-sfs.
    ///
    /// A refactored version of est-sfs (https://doi.org/10.1534/genetics.118.301120) is used to obtain ancestral
    /// probabilities on major and minor alleles by fitting Jukes-Cantor (jc), Kimura two-parameter (kimura) or
    /// a six symmetrical rates (r6) substitution model. If `--method parsimony` is used, the tool skips model
    /// fitting and only polarizes sites where all observed outgroup alleles agrees.
    Polarize {
        /// Directory containing binary MAF files
        #[arg(short, long, value_name = "maf.mmdb")]
        data_dir: PathBuf,

        /// VCF file
        #[arg(short, long, value_name = "specie.vcf.gz")]
        vcf: PathBuf,

        /// Comma-separated list of outgroups, e.g: panTro4,ponAbe2,gorGor6
        #[arg(short = 's', long)]
        outgroup: String,

        /// Method to polarize VCF file
        #[arg(short = 'm', long, value_enum)]
        method: Option<PolarizationMethod>,

        /// Number of random starts
        #[arg(short = 'n', long, default_value_t = 10, value_name = "N")]
        nrandom: usize,
        /*/// Output TSV file
        #[arg(short, long, value_name = "output.tsv.gz")]
        output: Option<PathBuf>,*/
    },
>>>>>>> Stashed changes
    /// Debug an index file's structure
    DebugIndex {
        /// Path to index file
        #[arg(value_name = "index_file")]
        path: PathBuf,
    },
}

fn write_maf_header(file: &mut File, header: &maftk::io::MafHeader) -> std::io::Result<()> {
    write!(file, "##maf version={}", header.version)?;
    if let Some(scoring) = &header.scoring {
        write!(file, " scoring={}", scoring)?;
    }
    if let Some(program) = &header.program {
        write!(file, " program={}", program)?;
    }
    writeln!(file)?;
    writeln!(file) // Extra newline after header
}

fn write_block(file: &mut File, block: &maftk::io::AlignmentBlock) -> std::io::Result<()> {
    // Write alignment line
    write!(file, "a")?;
    if let Some(score) = block.score {
        write!(file, " score={}", score)?;
    }
    if let Some(pass) = block.pass {
        write!(file, " pass={}", pass)?;
    }
    writeln!(file)?;

    // Write sequence lines
    for seq in &block.sequences {
        writeln!(
            file,
            "s {} {} {} {} {} {}",
            seq.src,
            seq.start,
            seq.size,
            if seq.strand == maftk::io::Strand::Forward {
                "+"
            } else {
                "-"
            },
            seq.src_size,
            seq.text
        )?;
    }

    // Write info lines
    for info in &block.infos {
        writeln!(
            file,
            "i {} {} {} {} {}",
            info.src,
            match info.left_status {
                maftk::io::StatusChar::Contiguous => "C",
                maftk::io::StatusChar::Intervening => "I",
                maftk::io::StatusChar::New => "N",
                maftk::io::StatusChar::NewBridged => "n",
                maftk::io::StatusChar::Missing => "M",
                maftk::io::StatusChar::Tandem => "T",
            },
            info.left_count,
            match info.right_status {
                maftk::io::StatusChar::Contiguous => "C",
                maftk::io::StatusChar::Intervening => "I",
                maftk::io::StatusChar::New => "N",
                maftk::io::StatusChar::NewBridged => "n",
                maftk::io::StatusChar::Missing => "M",
                maftk::io::StatusChar::Tandem => "T",
            },
            info.right_count,
        )?;
    }

    writeln!(file) // Extra newline between blocks
}

fn get_block_region(block: &maftk::io::AlignmentBlock) -> Option<(String, u64, u64)> {
    // Get the first sequence in the block
    let first_seq = block.sequences.first()?;

    // Extract chromosome from source (assumes format like "hg38.chr1")
    let chr = first_seq.src.split('.').nth(1)?;

    // Calculate end position
    let end = first_seq.start + first_seq.size;

    Some((chr.to_string(), first_seq.start, end))
}

struct ProcessStats {
    total_blocks: u64,
    filtered_blocks: u64,
}

fn split_maf(
    input: &Path,
    output_dir: &Path,
    min_length: u64,
) -> Result<ProcessStats, Box<dyn std::error::Error>> {
    // Create output directory if it doesn't exist
    create_dir_all(output_dir)?;

    let mut maf = MafReader::from_file(input)?;
    let header = maf.read_header()?.clone();

    let mut current_file: Option<(File, String)> = None;
    let mut filtered_blocks = 0;
    let mut processed_blocks = 0;

    while let Some(block) = maf.next_block()? {
        processed_blocks += 1;

        // Check if block meets minimum length requirement
        if block.sequences.first().map_or(0, |seq| seq.size) < min_length {
            filtered_blocks += 1;
            continue;
        }

        if let Some((chr, start, end)) = get_block_region(&block) {
            let filename = format!("{}_{}_{}.maf", chr, start, end);
            let filepath = output_dir.join(&filename);

            // If this is a new file or different region
            if current_file
                .as_ref()
                .map(|(_, name)| name != &filename)
                .unwrap_or(true)
            {
                // Create new file
                let mut file = File::create(&filepath)?;
                write_maf_header(&mut file, &header)?;
                current_file = Some((file, filename));
            }

            // Write block to current file
            if let Some((ref mut file, _)) = current_file {
                write_block(file, &block)?;
            }

            if processed_blocks % 100 == 0 {
                eprint!(".");
            }
        }
    }

    Ok(ProcessStats {
        total_blocks: processed_blocks,
        filtered_blocks,
    })
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let cli = Cli::parse();

    // Set up tracing level based on verbosity argument
    let level = match cli.verbosity.to_lowercase().as_str() {
        "trace" => tracing::Level::TRACE,
        "debug" => tracing::Level::DEBUG,
        "info" => tracing::Level::INFO,
        "warn" => tracing::Level::WARN,
        "error" => tracing::Level::ERROR,
        _ => {
            eprintln!("Invalid verbosity level: {}", cli.verbosity);
            std::process::exit(1);
        }
    };

    // Initialize logger with default level INFO
    tracing_subscriber::fmt()
        .with_writer(std::io::stderr)
        .without_time()
        .with_max_level(level)
        .init();

    match cli.command {
        Commands::Binary {
            input,
            output_dir,
            min_length,
        } => {
            if input.contains('*') || input.contains('?') {
                // Use glob version for wildcard patterns
                convert_to_binary_glob(&input, &output_dir, min_length)?;
            } else {
                // Use original version for single files
                convert_to_binary(Path::new(&input), &output_dir, min_length)?;
            }
        }
        Commands::Split {
            input,
            output_dir,
            min_length,
        } => {
            let stats = split_maf(&input, &output_dir, min_length)?;
            println!("\nProcessing complete:");
            println!("Total blocks processed: {}", stats.total_blocks);
            println!(
                "Blocks filtered (length < {}): {}",
                min_length, stats.filtered_blocks
            );
            println!(
                "Blocks written: {}",
                stats.total_blocks - stats.filtered_blocks
            );
        }
        Commands::Query {
            region,
            data_dir,
            output_dir,
            no_color,
<<<<<<< Updated upstream
            intersect_only,
            stats,
            all_pairwise,
        } => {
            let (chromosome, start, end) = parse_range(&region)?;

=======
            trimming,
            min_size,
            min_species,
            max_size,
            merge,
            stats,
            all_pairwise,
        } => {
>>>>>>> Stashed changes
            // Get the overlapping alignment blocks
            let (blocks, species_dict) =
                query_alignments(&data_dir, chromosome, start, end, intersect_only)?;

<<<<<<< Updated upstream
            if stats {
                for (i, block) in blocks.iter().enumerate() {
                    let focal_species = if all_pairwise {
                        None
                    } else {
                        // the first sequence in the block is always the reference
                        let idx = block.sequence_metadata[0].species_idx;
                        Some(species_dict.get_species(idx).unwrap())
                    };

                    if let Some(stats) = block.calc_stats(Some(start), Some(end), None, None) {
                        let mut df = calc_block_statistics(&stats, &species_dict, focal_species)?;
                        if let Some(dir) = output_dir.as_ref() {
                            create_dir_all(dir)?;
                            let filepath = format!("block_{}.tsv.gz", i);
                            let path = dir.join(&filepath);
                            let writer = OutputStream::builder()
                                .filepath(Some(path))
                                .compression_level(None)
                                .build();
                            CsvWriter::new(writer.writer()?)
                                .include_header(true)
                                .with_separator(b'\t')
                                .finish(&mut df)?;
                        } else {
                            print_block_statistics(&df, i);
                        }
                    } else {
                        warn!("Block {} didn't have statistics", i);
                    }
                }
            } else if let Some(dir) = output_dir {
                create_dir_all(&dir)?;
                for (i, block) in blocks.iter().enumerate() {
                    let filepath = format!("block_{}.fa.gz", i);
                    let path = dir.join(&filepath);
                    block.write_fasta(Some(&path), &species_dict, chromosome)?;
                }
            } else {
                // We print to screen rather than write to FASTA directory.
                print_alignments(blocks, &species_dict, !no_color);
=======
            /*let species_dict: SpeciesDictionary = store
            .metadata()
            .expect("Invalid metadata.");*/
            let stored_meta: StoreMetadata = store.metadata().expect("Invalid metadata.");
            let species_dict: SpeciesDictionary = stored_meta.species;
            let chrom_dict: ChromDictionary = stored_meta.chroms;

            let num_species = species_dict.len();

            let mut species_names: Vec<String> = vec![String::new(); num_species];
            for idx in 0..num_species {
                species_names[idx] = species_dict
                    .get_species(idx as u32)
                    .unwrap_or("unknown")
                    .to_owned();
            }

            if let Some(region_str) = region {
                // Handle single range case
                let (chromosome, start, end) = parse_range(&region_str)?;
                println!("{:?}", start);
                /*let (blocks, species_dict) = if intersect_only{
                    query_alignments(&data_dir, chromosome, start, end, intersect_only)?
                } else if intersect{
                    query_alignments_gapless(&data_dir, chromosome, start, end, intersect)?
                } else{
                    query_alignments(&data_dir, chromosome, start, end, intersect_only)?
                };*/

                let blocks = query_alignments_with_store(
                    &mut store,
                    &chromosome,
                    start,
                    end,
                    trimming.unwrap_or(Intersect::None),
                )?;

                if stats {
                    for (i, block) in blocks.iter().enumerate() {
                        let focal_species = if all_pairwise {
                            None
                        } else {
                            // the first sequence in the block is always the reference
                            let idx = block.sequence_metadata[0].species_idx;
                            Some(species_dict.get_species(idx).unwrap())
                        };

                        if let Some(stats) = block.calc_stats(Some(start), Some(end), None, None) {
                            let mut df =
                                calc_block_statistics(&stats, &species_dict, focal_species)?;
                            if let Some(dir) = output_dir.as_ref() {
                                create_dir_all(dir)?;
                                let filepath = format!("block_{}.tsv.gz", i);
                                let path = dir.join(&filepath);
                                let writer = OutputStream::builder()
                                    .filepath(Some(path))
                                    .compression_level(None)
                                    .build();
                                CsvWriter::new(writer.writer()?)
                                    .include_header(true)
                                    .with_separator(b'\t')
                                    .finish(&mut df)?;
                            } else {
                                print_block_statistics(&df, i);
                            }
                        } else {
                            warn!("Block {} didn't have statistics", i);
                        }
                    }
                } else if let Some(dir) = output_dir {
                    create_dir_all(&dir)?;
                    for (_i, block) in blocks.iter().enumerate() {
                        let filepath = format!("block_{}_{}_{}.fa.gz", chromosome, start, end);
                        let path = dir.join(&filepath);
                        block.write_fasta(Some(&path), &species_dict, &chrom_dict)?;
                    }
                } else {
                    //We print to screen rather than write to FASTA directory.
                    print_alignments(blocks, &species_dict, !no_color);
                }
            } else if let Some(ranges_path) = regions {
                let input_stream = InputStream::new(&ranges_path);
                let stream = input_stream.reader()?;
                let boxed_reader: Box<dyn Read> = Box::new(stream);

                let mut reader = ReaderBuilder::new()
                    .comment(Some(b'#'))
                    .delimiter(b'\t')
                    .has_headers(false)
                    .from_reader(boxed_reader);

                //let output_path = output.expect("FATAL: Output path is required but was not provided.");
                //let mut out = OutputStream::new(Some(&output_path)).writer()?;

                //let num_species = species_dict.len() as usize;
                //let mut block_cache = BlockCache::new(1000);

                let mut seen_blocks: HashSet<(String, u32, u32)> = HashSet::new();

                // For merge mode: global collection across all BED rows.
                // Value is Vec<(chromosome, MafBlock)> to support cross-chrom sorting.
                let mut global_blocks: HashMap<String, Vec<(String, MafBlock)>> = HashMap::new();
                let mut seen_raw: HashSet<(String, String, u32, u32)> = HashSet::new();
                let mut is_bedgraph = false;

                // Parse --min-species into ordered species indices (preserving CLI order).
                // None = no pre-filter; intersection computed per group at flush time.
                let required_indices: Option<Vec<u32>> = if let Some(ref s) = min_species {
                    Some(
                        s.split(',')
                            .filter(|n| !n.is_empty())
                            .map(|name| {
                                species_dict
                                    .get_index(name)
                                    .ok_or_else(|| format!("Unknown species: {}", name))
                            })
                            .collect::<Result<Vec<_>, _>>()?,
                    )
                } else {
                    None
                };

                let max_sz = max_size.unwrap_or(u32::MAX);
                let min_sz = min_size.unwrap_or(0);

                for result in reader.records() {
                    let record = result?;
                    let chromosome = record.get(0).ok_or("Missing chromosome")?;
                    let start: u32 = record.get(1).ok_or("Missing start coordinate")?.parse()?;
                    let end: u32 = record.get(2).ok_or("Missing end coordinate")?.parse()?;
                    let label: Option<&str> = record.get(3);
                    if label.is_some() {
                        is_bedgraph = true;
                    }

                    //let blocks: &[MafBlock] = store.get_overlapping(&chrom, start, end)?;
                    //let blocks_raw: &[MafBlock] = store.get_overlapping(chromosome, start, end)?;

                    let blocks = query_alignments_with_store(
                        &mut store,
                        &chromosome,
                        start,
                        end,
                        trimming.unwrap_or(Intersect::None),
                    )?;

                    //print_alignments(blocks, &species_dict, !no_color);

                    if stats {
                        for (i, block) in blocks.iter().enumerate() {
                            let focal_species = if all_pairwise {
                                None
                            } else {
                                // the first sequence in the block is always the reference
                                let idx = block.sequence_metadata[0].species_idx;
                                Some(species_dict.get_species(idx).unwrap())
                            };

                            if let Some(stats) =
                                block.calc_stats(Some(start), Some(end), None, None)
                            {
                                let mut df =
                                    calc_block_statistics(&stats, &species_dict, focal_species)?;
                                if let Some(dir) = output_dir.as_ref() {
                                    create_dir_all(dir)?;
                                    let filepath = format!("block_{}.tsv.gz", i);
                                    let path = dir.join(&filepath);
                                    let writer = OutputStream::builder()
                                        .filepath(Some(path))
                                        .compression_level(None)
                                        .build();
                                    CsvWriter::new(writer.writer()?)
                                        .include_header(true)
                                        .with_separator(b'\t')
                                        .finish(&mut df)?;
                                } else {
                                    print_block_statistics(&df, i);
                                }
                            } else {
                                warn!("Block {} didn't have statistics", i);
                            }
                        }
                    } else if let Some(dir) = output_dir.as_ref() {
                        create_dir_all(dir)?;

                        if merge {
                            // ── MERGE MODE: collect globally, merge after BED loop ──────
                            // group_key: label (bedgraph) or chromosome (bed)
                            let group_key = label.unwrap_or(chromosome);
                            for block in blocks.into_iter() {
                                let (bs, be) = block.get_reference_region(&species_dict);
                                if seen_raw.insert((
                                    group_key.to_string(),
                                    chromosome.to_string(),
                                    bs,
                                    be,
                                )) {
                                    global_blocks
                                        .entry(group_key.to_string())
                                        .or_default()
                                        .push((chromosome.to_string(), block));
                                }
                            }
                        } else {
                            // ── INDIVIDUAL MODE (default) ────────────────────────────────
                            // Write each unique block once, deduplicated across BED rows.
                            for block in blocks.iter() {
                                let ref_meta = &block.sequence_metadata[0];
                                let ref_start = ref_meta.start;
                                let ref_end = ref_meta.start + ref_meta.size;
                                let key = (chromosome.to_string(), ref_start, ref_end);
                                if seen_blocks.insert(key) {
                                    let filepath = if let Some(lbl) = label {
                                        format!(
                                            "block_{}_{}_{}_{}.fa.gz",
                                            lbl, chromosome, ref_start, ref_end
                                        )
                                    } else {
                                        format!(
                                            "block_{}_{}_{}.fa.gz",
                                            chromosome, ref_start, ref_end
                                        )
                                    };
                                    block.write_fasta(
                                        Some(&dir.join(filepath)),
                                        &species_dict,
                                        &chrom_dict,
                                    )?;
                                }
                            }
                        }
                    } else {
                        // Print to screen.
                        print_alignments(blocks, &species_dict, !no_color);
                    }
                }

                // ── MERGE MODE phase 2: sort globally collected blocks and merge ──
                if merge {
                    info!("Merging blocks");
                    if let Some(dir) = output_dir.as_ref() {
                        create_dir_all(dir)?;

                        // Shared species filter closure — same logic for both BED and BEDgraph paths.
                        let check_block = |block: &MafBlock| -> bool {
                            match &required_indices {
                                None => true,
                                Some(req) => {
                                    let present: HashSet<u32> = block
                                        .sequence_metadata
                                        .iter()
                                        .map(|m| m.species_idx)
                                        .collect();
                                    req.iter().all(|idx| present.contains(idx))
                                }
                            }
                        };

                        if is_bedgraph {
                            // ── BEDGRAPH MERGE: one output file per label ──────────────
                            // All blocks for a label are concatenated regardless of gaps.
                            let mut labels: Vec<String> = global_blocks.keys().cloned().collect();
                            labels.sort();
                            for label in labels {
                                let mut pairs = global_blocks.remove(&label).unwrap();
                                // Sort by (chromosome, start) for deterministic cross-chrom order.
                                pairs.sort_by_key(|(chrom, b)| {
                                    (chrom.clone(), b.sequence_metadata[0].start)
                                });
                                let label_blocks: Vec<MafBlock> =
                                    pairs.into_iter().map(|(_, b)| b).collect();

                                let valid: Vec<&MafBlock> =
                                    label_blocks.iter().filter(|b| check_block(b)).collect();
                                let n_dropped = label_blocks.len() - valid.len();
                                if n_dropped > 0 {
                                    warn!(
                                        "Label '{}': {}/{} blocks dropped — missing required species. \
                                         Skipping label (no partial output).",
                                        label,
                                        n_dropped,
                                        label_blocks.len()
                                    );
                                    continue;
                                }
                                if valid.is_empty() {
                                    warn!(
                                        "Label '{}': no blocks passed species filter, skipping",
                                        label
                                    );
                                    continue;
                                }

                                let total_ref_size: u32 =
                                    valid.iter().map(|b| b.sequence_metadata[0].size).sum();
                                if total_ref_size < min_sz {
                                    continue;
                                }

                                let effective_species: Vec<u32> = match &required_indices {
                                    Some(req) => req.clone(),
                                    None => {
                                        let mut common: HashSet<u32> = valid[0]
                                            .sequence_metadata
                                            .iter()
                                            .map(|m| m.species_idx)
                                            .collect();
                                        for blk in &valid[1..] {
                                            let blk_sp: HashSet<u32> = blk
                                                .sequence_metadata
                                                .iter()
                                                .map(|m| m.species_idx)
                                                .collect();
                                            common =
                                                common.intersection(&blk_sp).copied().collect();
                                        }
                                        let mut s: Vec<u32> = common.into_iter().collect();
                                        s.sort();
                                        s
                                    }
                                };

                                if effective_species.is_empty() {
                                    warn!(
                                        "Label '{}': empty species intersection across blocks, skipping",
                                        label
                                    );
                                    continue;
                                }

                                let merged = MafBlock::merge_blocks(&valid, &effective_species)?;
                                let path = dir.join(format!("{}.fa.gz", label));
                                merged.write_fasta(Some(&path), &species_dict, &chrom_dict)?;
                            }
                        } else {
                            // ── BED MERGE: contiguity-based merge per chromosome ───────────
                            let mut chroms: Vec<String> = global_blocks.keys().cloned().collect();
                            chroms.sort();
                            for chrom in chroms {
                                let pairs = global_blocks.remove(&chrom).unwrap();
                                let mut chrom_blocks: Vec<MafBlock> =
                                    pairs.into_iter().map(|(_, b)| b).collect();
                                chrom_blocks.sort_by_key(|b| b.sequence_metadata[0].start);

                                let flush_fn = |group: &[&MafBlock],
                                            gs: u32,
                                            ge: u32,
                                            gsize: u32,
                                            seen: &mut HashSet<(String, u32, u32)>|
                             -> Result<(), Box<dyn std::error::Error>> {
                                if group.is_empty() {
                                    return Ok(());
                                }
                                let key = (chrom.to_string(), gs, ge);
                                if !seen.insert(key) || gsize < min_sz {
                                    return Ok(());
                                }
                                let effective_species: Vec<u32> = match &required_indices {
                                    Some(req) => req.clone(),
                                    None => {
                                        let mut common: HashSet<u32> = group[0]
                                            .sequence_metadata
                                            .iter()
                                            .map(|m| m.species_idx)
                                            .collect();
                                        for blk in &group[1..] {
                                            let blk_sp: HashSet<u32> = blk
                                                .sequence_metadata
                                                .iter()
                                                .map(|m| m.species_idx)
                                                .collect();
                                            common =
                                                common.intersection(&blk_sp).copied().collect();
                                        }
                                        let mut sorted: Vec<u32> = common.into_iter().collect();
                                        sorted.sort();
                                        sorted
                                    }
                                };
                                let merged = MafBlock::merge_blocks(group, &effective_species)?;
                                let ref_size = merged.sequence_metadata[0].size;
                                if max_sz < u32::MAX && ref_size > max_sz {
                                    let parts = MafBlock::split_block(&merged, max_sz)?;
                                    for part in &parts {
                                        let (ps, pe) = part.get_reference_region(&species_dict);
                                        let path = dir.join(format!(
                                            "block_{}_{}_{}.fa.gz",
                                            chrom, ps, pe
                                        ));
                                        part.write_fasta(Some(&path), &species_dict, &chrom_dict)?;
                                    }
                                } else {
                                    let path = dir.join(format!(
                                        "block_{}_{}_{}.fa.gz",
                                        chrom, gs, ge
                                    ));
                                    merged.write_fasta(Some(&path), &species_dict, &chrom_dict)?;
                                }
                                Ok(())
                            };

                                let mut group: Vec<&MafBlock> = Vec::new();
                                let mut group_ref_size: u32 = 0;
                                let mut group_start: u32 = 0;
                                let mut group_end: u32 = 0;

                                for block in chrom_blocks.iter() {
                                    if !check_block(block) {
                                        flush_fn(
                                            &group,
                                            group_start,
                                            group_end,
                                            group_ref_size,
                                            &mut seen_blocks,
                                        )?;
                                        group.clear();
                                        group_ref_size = 0;
                                        continue;
                                    }
                                    let (bs, be) = block.get_reference_region(&species_dict);
                                    let block_size = be - bs;
                                    if group.is_empty() {
                                        group.push(block);
                                        group_start = bs;
                                        group_end = be;
                                        group_ref_size = block_size;
                                        continue;
                                    }
                                    if bs == group_end {
                                        if max_sz < u32::MAX && group_ref_size + block_size > max_sz
                                        {
                                            flush_fn(
                                                &group,
                                                group_start,
                                                group_end,
                                                group_ref_size,
                                                &mut seen_blocks,
                                            )?;
                                            group.clear();
                                            group_start = bs;
                                            group_ref_size = 0;
                                        }
                                        group.push(block);
                                        group_end = be;
                                        group_ref_size += block_size;
                                    } else if be <= group_end {
                                        warn!(
                                            "Block {}:{}-{} contained in current group {}:{}-{}; skipping",
                                            chrom, bs, be, chrom, group_start, group_end
                                        );
                                    } else if bs < group_end {
                                        warn!(
                                            "Block {}:{}-{} partially overlaps group {}:{}-{}; flushing",
                                            chrom, bs, be, chrom, group_start, group_end
                                        );
                                        flush_fn(
                                            &group,
                                            group_start,
                                            group_end,
                                            group_ref_size,
                                            &mut seen_blocks,
                                        )?;
                                        group.clear();
                                        group.push(block);
                                        group_start = bs;
                                        group_end = be;
                                        group_ref_size = block_size;
                                    } else {
                                        flush_fn(
                                            &group,
                                            group_start,
                                            group_end,
                                            group_ref_size,
                                            &mut seen_blocks,
                                        )?;
                                        group.clear();
                                        group.push(block);
                                        group_start = bs;
                                        group_end = be;
                                        group_ref_size = block_size;
                                    }
                                }
                                flush_fn(
                                    &group,
                                    group_start,
                                    group_end,
                                    group_ref_size,
                                    &mut seen_blocks,
                                )?;
                            }
                        } // end else (BED merge)
                    }
                }
>>>>>>> Stashed changes
            }
        }
        Commands::Stats {
            region,
            regions,
            output,
            species,
            data_dir,
            include_rates,
            has_header,
            dont_cache,
        } => {
            let species = HashSet::from_iter(species.split(',').map(String::from));

            if let Some(region_str) = region {
                // Handle single range case
                let (seqname, start, end) = parse_range(&region_str)?;
                stats_command_range(
                    seqname,
                    start,
                    end,
                    output.as_deref(),
                    species,
                    &data_dir,
                    include_rates,
                )?;
            } else if let Some(ranges_path) = regions {
                // Handle multiple regions from BED file
                stats_command_ranges(
                    &ranges_path,
                    output.as_deref(),
                    species,
                    &data_dir,
                    include_rates,
                    has_header,
                    !dont_cache,
                )?;
            } else {
                panic!("Invalid options");
            }
        }
<<<<<<< Updated upstream
=======
        Commands::Polarize {
            data_dir,
            vcf,
            outgroup,
            method,
            nrandom,
            //output
        } => {
            let vcf_out: PathBuf = {
                let vcf_name = &mut vcf.clone();
                let fname = vcf_name.file_name().unwrap().to_string_lossy();
                let base = fname.strip_suffix(".vcf.gz").unwrap();
                vcf_name.set_file_name(format!("{base}.polarized.vcf.gz"));
                vcf_name.to_path_buf()
            };

            match method {
                Some(m) => {
                    info!(
                        "Running {:?} polarization. Polarized alleles will be written at {:?}",
                        m, &vcf_out
                    );
                }
                None => {
                    warn!(
                        "No polarization method selected using {:?} two-parameter fit by default",
                        PolarizationMethod::Kimura
                    );
                }
            }

            let outgroup_names = parse_outgroups_ordered(&outgroup);
            let n_outgroup = outgroup_names.len();

            // Phase 1 collector for JC/K2/R6
            let mut collected = CollectedData::default();

            // Get the overlapping alignment blocks
            let mut store = GenomicDataStore::<MafBlock>::open(&data_dir, None)?;

            /*let species_dict: SpeciesDictionary = store
            .metadata()
            .expect("Invalid metadata.");*/
            let stored_meta: StoreMetadata = store.metadata().expect("Invalid metadata.");
            let species_dict: SpeciesDictionary = stored_meta.species;
            let chrom_dict: ChromDictionary = stored_meta.chroms;

            let num_species = species_dict.len();

            let mut species_names: Vec<String> = vec![String::new(); num_species];
            for idx in 0..num_species {
                species_names[idx] = species_dict
                    .get_species(idx as u32)
                    .unwrap_or("unknown")
                    .to_owned();
            }

            // write tsv
            //let output_path = output.expect("FATAL: Output path is required but was not provided.");
            //let mut out = OutputStream::new(Some(&output_path)).writer()?;

            let output_path: PathBuf = vcf
                .parent()
                .unwrap_or(Path::new("."))
                .join(format!("{}_positions.tsv.gz", species_names[0]));

            let mut out = OutputStream::new(Some(&output_path)).writer()?;

            write!(out, "ref_contig\tref_pos")?;
            for sp_idx in 0..species_dict.len() {
                let name = species_dict.get_species(sp_idx as u32).unwrap_or("unknown");
                write!(out, "\t{}", name)?;
            }
            writeln!(out)?;

            // Cache 1 query to avoid decompress multiple time same block
            let mut block_cache = BlockCache::new(1);

            // VCF reader
            let total_time = Instant::now();
            let total_variants = {
                let mut r = vcf::io::reader::Builder::default().build_from_path(&vcf)?;
                r.read_header()?; // skip header
                r.records().count()
            };
            let query_time = total_time.elapsed();
            info!("Time to count variants: {:?}", query_time);

            let mut reader = vcf::io::reader::Builder::default().build_from_path(&vcf)?;
            let header = reader.read_header()?;

            let mut vcf_writer = vcf::io::writer::Builder::default().build_from_path(&vcf_out)?;
            vcf_writer.write_header(&header)?;

            // Path for est-sfs input file
            let est_sfs_out: PathBuf = {
                let mut p = vcf.clone();
                let fname = p.file_name().unwrap().to_string_lossy();
                let base = fname.strip_suffix(".vcf.gz").unwrap_or(&fname);
                p.set_file_name(format!("{base}.est_sfs.txt"));
                p
            };

            let mut est_writer = BufWriter::new(
                OpenOptions::new()
                    .write(true)
                    .create(true)
                    .truncate(true) // overwrite to empty if exists
                    .open(&est_sfs_out)?,
            );

            let report_every: usize = if total_variants > 1_000_000 {
                1_000_000
            } else if total_variants >= 100_000 {
                100_000
            } else {
                10_000
            };

            let total_time = Instant::now();
            let mut processed: usize = 0;
            let mut positions_to_polarize: HashSet<PosKey> = HashSet::new();

            let polarizig_msg = match method {
                Some(PolarizationMethod::Parsimony) => "Polarizing",
                _ => "Collecting",
            };
            info!("{} variants 0/{}", polarizig_msg, total_variants);
            for row in reader.records() {
                let record = row?;
                processed += 1;

                if processed % report_every == 0 || processed == total_variants {
                    info!(
                        "{} variants {}/{}",
                        polarizig_msg, processed, total_variants
                    );
                }

                let chrom = record.reference_sequence_name().to_string();

                let end: u32 = record
                    .variant_start()
                    .map_or(0, |res_p| res_p.map_or(0, |p| p.get() as u32));
                let start: u32 = end - 1;

                let ref_allel = record.reference_bases().to_string();

                let alt_allel: String = record
                    .alternate_bases()
                    .iter()
                    .filter_map(Result::ok)
                    .map(|a| a.to_string())
                    .next()
                    .expect("no alternate bases found");

                let info = record.info();

                let an: i32 = match info.get(&header, "AN") {
                    Some(Ok(Some(Value::Integer(v)))) if v >= 0 => v as i32,
                    _ => 0,
                };

                let ac: i32 = match info.get(&header, "AC") {
                    Some(Ok(Some(Value::Array(Array::Integer(values))))) => {
                        // iterator over Result<Option<i32>, _>
                        let mut iter = values.iter();
                        if let Some(Ok(Some(v))) = iter.next() {
                            v as i32
                        } else {
                            0
                        }
                    }
                    _ => 0,
                };

                let af: f32 = match info.get(&header, "AF") {
                    Some(Ok(Some(Value::Array(Array::Float(values))))) => {
                        let mut iter = values.iter();
                        if let Some(Ok(Some(v))) = iter.next() {
                            v as f32
                        } else {
                            0.0
                        }
                    }
                    _ => 0.0,
                };

                let n_total: u16 = an.try_into().unwrap();
                let n_alt: u16 = ac.max(0).try_into().unwrap();
                let n_ref: u16 = n_total.saturating_sub(n_alt);

                let blocks: &[MafBlock] = store.get_overlapping(&chrom, start, end)?;

                if blocks.is_empty() {
                    continue;
                }

                // Assuming a SNP will not match more than 1 block
                let block: &MafBlock = blocks.first().expect("expected at least one block");

                if block.sequence_metadata.len() < n_outgroup {
                    continue;
                }

                // map genomic pos to alignment column
                let col_idx = match query_snp_index(&block, &mut block_cache, start) {
                    Ok(res) => res,
                    Err(_) => continue, // fall back or log
                };

                let sequences = block_cache.get_or_insert(block)?;

                // Bases for all species in block order
                // One base per species for this SNP row, default "N"
                let mut row_bases = vec!["N".to_string(); num_species];
                let mut row_chrom: Vec<&str> = vec![""; num_species]; // or "N"
                let mut row_pos: Vec<i32> = vec![-1; num_species]; // match coord_vector type
                let mut row_strand: Vec<bool> = vec![false; num_species];

                for (meta, seq) in block.sequence_metadata.iter().zip(sequences.iter()) {
                    let pos_vec = coord_vector_from_alignment(seq, meta.start, meta.size);
                    let idx = meta.species_idx as usize;

                    let base = seq.as_bytes().get(col_idx).copied().unwrap_or(b'N') as char;
                    row_bases[idx] = base.to_string();

                    row_chrom[idx] = chrom_dict.get_species(meta.chrom_idx).unwrap_or("unknown");
                    row_pos[idx] = pos_vec[col_idx];
                    row_strand[idx] = meta.strand;
                }

                if let Some(PolarizationMethod::Parsimony) = method {
                    //Parsimony if outgroup do not have same allele continue
                    let mut outgroup_aa = HashSet::new();
                    for name in &outgroup_names {
                        if let Some(idx) = species_dict.get_index(name) {
                            outgroup_aa.insert(row_bases[idx as usize].clone());
                        }
                    }

                    if outgroup_aa.len() > 1 {
                        continue;
                    } else {
                        let polarized = parsimony_ancestral(
                            &header,
                            &record,
                            &outgroup_aa,
                            ac,
                            af,
                            an,
                            &ref_allel,
                            &alt_allel,
                        )?;

                        match polarized {
                            Some(modified_record) => {
                                // Write the swapped version
                                //println!("{:?}",end);
                                vcf_writer.write_variant_record(&header, &modified_record)?;
                            }
                            None => {
                                // Write the original version
                                vcf_writer.write_record(&header, &record)?;
                            }
                        }
                    }
                } else {
                    // Convert REF/ALT string to Base
                    let ref_base = Base::from_str(&ref_allel);
                    let alt_base = Base::from_str(&alt_allel);

                    // Skip non-SNPs / ambiguous bases if you like
                    if ref_base == Base::N || alt_base == Base::N {
                        continue;
                    }

                    // Decide major/minor in the sample
                    let (major, minor, n_major) = if n_ref >= n_alt {
                        (ref_base, alt_base, n_ref)
                    } else {
                        (alt_base, ref_base, n_alt)
                    };

                    // Collect outgroup bases in a fixed order
                    let mut out_bases: Vec<Base> = vec![Base::N; outgroup_names.len()];

                    for (i, name) in outgroup_names.iter().enumerate() {
                        if let Some(idx) = species_dict.get_index(name) {
                            // println!("{} {} {}",name, idx, row_bases[idx as usize]);
                            let base_char = row_bases[idx as usize].chars().next().unwrap_or('N');
                            out_bases[i] = Base::from_char(base_char);
                        }
                    }

                    if out_bases.iter().filter(|b| **b == Base::N).count() > 1 {
                        continue;
                    }

                    // Ingroup counts (A,C,G,T)
                    let mut ingroup_counts = [0_i32; 4];

                    // n_total, n_ref, n_alt already computed earlier from AN/AC
                    if let Some(idx) = base_to_index(ref_base) {
                        ingroup_counts[idx] += n_ref as i32;
                    }
                    if let Some(idx) = base_to_index(alt_base) {
                        ingroup_counts[idx] += n_alt as i32;
                    }

                    // If you want to strictly require biallelic SNPs of A/C/G/T only:
                    // if ingroup_counts.iter().sum::<i32>() != an { continue; }
                    //vcf_writer.write_record(&header,&record)?;

                    // Write ingroup counts
                    write!(
                        est_writer,
                        "{},{},{},{}",
                        ingroup_counts[0], ingroup_counts[1], ingroup_counts[2], ingroup_counts[3]
                    )?;

                    // Outgroup counts
                    for b in &out_bases {
                        let c = base_to_counts(*b);
                        write!(est_writer, "\t{},{},{},{}", c[0], c[1], c[2], c[3])?;
                    }
                    writeln!(est_writer)?;

                    // Build the config key and store it
                    let key = ConfigKey {
                        major: major,
                        minor: minor,
                        n_major: n_major,
                        n_total: n_total,
                        outgroups: out_bases,
                    };

                    collected.add_site(key);
                    positions_to_polarize.insert(PosKey {
                        chrom: chrom.clone(),
                        pos: end.clone(),
                    });
                }

                // inside SNP loop, after you've built row_bases:
                let n = row_bases.len();
                write!(out, "{}\t{}", chrom, end)?;
                for i in 0..n {
                    write!(
                        out,
                        "\t{},{},{},{}",
                        row_chrom[i], row_pos[i], row_bases[i], row_strand[i]
                    )?;
                }
                writeln!(out)?;
            }

            let query_time = total_time.elapsed();
            let total_pol_time = Instant::now();

            if !matches!(method, Some(PolarizationMethod::Parsimony)) {
                info!(
                    "Time to collected {} total sites: {:?} ({} unique configs)",
                    &collected.n_sites_total,
                    query_time,
                    collected.configs.len()
                );

                /*let total_time = Instant::now();*/

                let mut variant_configs: Vec<ConfigRow> =
                    Vec::with_capacity(collected.configs.len());
                for (k, m) in collected.configs.iter() {
                    let minor_state: i16 = if k.n_major == k.n_total {
                        -1
                    } else {
                        k.minor as i16
                    };

                    let outgroup_counts: SmallVec<[i8; 8]> = base_to_states(&k.outgroups);
                    let major_state = k.major as i16;
                    let v = ConfigRow {
                        major: major_state,
                        minor: minor_state,
                        n_major: k.n_major,
                        n_total: k.n_total,
                        outgroups: outgroup_counts,
                        multiplicity: *m,
                    };

                    variant_configs.push(v);
                }
                /*let query_time = total_time.elapsed();
                info!("Time collect configs: {:?}",query_time);*/

                let total_time = Instant::now();
                //let nrandom = 10;
                let seed: u64 = rng().random();
                let fit = fit_substitution_model(
                    variant_configs.clone(),
                    n_outgroup,
                    method.unwrap_or(PolarizationMethod::Kimura),
                    nrandom,
                    seed,
                )
                .expect("Stage 1 fit failed");

                let k_str = fit
                    .branch_k
                    .iter()
                    .map(|v| format!("{:.4}", v))
                    .collect::<Vec<_>>()
                    .join(", ");

                let r6_str = fit
                    .r6_rates
                    .map(|rates| {
                        rates
                            .iter()
                            .map(|v| format!("{:.4}", v))
                            .collect::<Vec<_>>()
                            .join(", ")
                    })
                    .unwrap_or_else(|| "None".to_string());

                info!(
                    "Stage 1 fit: method={:?} n_outgroups={}\n\tNLL = {}\n\tk   = {:.4}\n\tK     = [{}]\n\tr6    = [{}]",
                    fit.method,
                    fit.n_outgroups,
                    fit.nll,
                    fit.kappa.unwrap_or(0.0),
                    k_str,
                    r6_str
                );
                /*info!("  NLL = {}", fit.nll);
                info!("  k   = {:.4}", fit.kappa.unwrap_or(0.0));
                info!("  K     = [{}]", k_str);
                info!("  r6    = [{}]", r6_str);*/
                let query_time = total_time.elapsed();
                info!("Time fit rates: {:?}", query_time);

                let total_time = Instant::now();
                let stage2 = fit_usfs_minor_count(
                    &variant_configs,
                    n_outgroup,
                    &fit,  // Stage1Fit
                    100,   // max_iter
                    1e-10, // tol
                );

                //println!("Stage 2 ln_l (polymorphic only) = {}", stage2.ln_l);
                //println!("Weights by minor count (index=c): {:?}", stage2.weights_by_minor_count);
                //println!("Expected uSFS (0..n): {:?}", stage2.expected_derived_counts);
                // Path for est-sfs input file
                let est_sfs_usfs_out: PathBuf = {
                    let mut p = vcf.clone();
                    let fname = p.file_name().unwrap().to_string_lossy();
                    let base = fname.strip_suffix(".vcf.gz").unwrap_or(&fname);
                    p.set_file_name(format!("{base}.usfs.txt"));
                    p
                };

                let mut usfs_writer = BufWriter::new(File::create(&est_sfs_usfs_out)?);
                writeln!(usfs_writer, "dac,sfs")?;
                for (i, s) in stage2.expected_derived_counts.iter().enumerate() {
                    writeln!(usfs_writer, "{:?},{:?}", i, s)?;
                }
                let query_time = total_time.elapsed();
                info!("Time to estimate uSFS: {:?}", query_time);

                // Write Metadata Header
                let est_sfs_p_anc_out: PathBuf = {
                    let mut p = vcf.clone();
                    let fname = p.file_name().unwrap().to_string_lossy();
                    let base = fname.strip_suffix(".vcf.gz").unwrap_or(&fname);
                    p.set_file_name(format!("{base}.p_anc.txt"));
                    p
                };

                let mut p_anc_writer = BufWriter::new(File::create(&est_sfs_p_anc_out)?);

                writeln!(p_anc_writer, "0 sites {}", positions_to_polarize.len())?;
                writeln!(p_anc_writer, "0 model {:?}", fit.method)?;
                writeln!(p_anc_writer, "0 ML {}", -fit.nll)?;
                writeln!(p_anc_writer, "0 Rates: {:?}", fit.branch_k)?;
                if let Some(k) = fit.kappa {
                    writeln!(p_anc_writer, "0 kappa {}", k)?;
                }
                writeln!(p_anc_writer, "0 Chrom Pos P-major-ancestral P-trees[...]")?;

                let mut reader = vcf::io::reader::Builder::default().build_from_path(&vcf)?;
                let header = reader.read_header()?;
                let mut _i: usize = 0;

                let mut processed: usize = 1;
                let variants_to_polarize = positions_to_polarize.len();
                for row in reader.records() {
                    let record = row?;
                    let chrom = record.reference_sequence_name().to_string();
                    let end: u32 = record
                        .variant_start()
                        .and_then(|res_p| res_p.ok())
                        .map(|p| p.get() as u32)
                        .unwrap_or(0);
                    let start: u32 = end - 1;

                    if !positions_to_polarize.contains(&PosKey {
                        chrom: chrom.clone(),
                        pos: end,
                    }) {
                        continue;
                    }

                    processed += 1;
                    if processed % report_every == 0 || processed == variants_to_polarize {
                        info!("Polarizing variants {}/{}", processed, variants_to_polarize);
                    }

                    // 4. Extract AC/AN from VCF
                    let info = record.info();

                    let an: i32 = match info.get(&header, "AN") {
                        Some(Ok(Some(Value::Integer(v)))) if v >= 0 => v as i32,
                        _ => 0,
                    };
                    let ac: i32 = match info.get(&header, "AC") {
                        Some(Ok(Some(Value::Array(Array::Integer(values))))) => values
                            .iter()
                            .next()
                            .and_then(|v| v.ok().flatten())
                            .map(|v| v as i32)
                            .unwrap_or(0),
                        _ => 0,
                    };
                    let af: f32 = match info.get(&header, "AF") {
                        Some(Ok(Some(Value::Array(Array::Float(values))))) => {
                            let mut iter = values.iter();
                            if let Some(Ok(Some(v))) = iter.next() {
                                v as f32
                            } else {
                                0.0
                            }
                        }
                        _ => 0.0,
                    };

                    // 6. Polarization Logic
                    let ref_allel = record.reference_bases().to_string();

                    let alt_allel = record
                        .alternate_bases()
                        .iter()
                        .next()
                        .and_then(|b| b.ok())
                        .map(|b| b.to_string())
                        .unwrap_or_else(|| "N".to_string());

                    // Get MAF Alignment Sequences
                    let blocks = store.get_overlapping(&chrom, start, end).map_err(|e| {
                        std::io::Error::new(std::io::ErrorKind::Other, e.to_string())
                    })?;

                    let block: &MafBlock = blocks.first().expect("expected at least one block");

                    if block.sequence_metadata.len() < n_outgroup {
                        continue;
                    }

                    // map genomic pos to alignment column
                    let col_idx = match query_snp_index(&block, &mut block_cache, start) {
                        Ok(res) => res,
                        Err(_) => continue, // fall back or log
                    };

                    let sequences = block_cache.get_or_insert(block)?;

                    let mut row_bases = vec!["N".to_string(); species_dict.len()];

                    for (meta, seq) in block.sequence_metadata.iter().zip(sequences.iter()) {
                        let idx = meta.species_idx as usize;
                        let base = seq.chars().nth(col_idx).unwrap_or('N');
                        row_bases[idx] = base.to_string();
                    }
                    let mut out_bases: Vec<Base> = vec![Base::N; outgroup_names.len()];

                    for (i, name) in outgroup_names.iter().enumerate() {
                        if let Some(idx) = species_dict.get_index(name) {
                            let base_char = row_bases[idx as usize].chars().next().unwrap_or('N');
                            out_bases[i] = Base::from_char(base_char);
                        }
                    }

                    // Call posterior_ancestral_per_site to get polarization decision
                    // Get polarization result with all info
                    let est_result = posterior_ancestral_per_site(
                        &header, &record, //&chrom,
                        //end,
                        ac, af, an, &ref_allel, &alt_allel, out_bases, &fit, &stage2,
                    )?;
                    _i += 1;
                    write!(
                        p_anc_writer,
                        "{} {} {} {:.6} ",
                        _i, chrom, end, est_result.p_major_anc
                    )?;
                    for val in est_result.pt {
                        write!(p_anc_writer, " {:.6}", val)?;
                    }
                    writeln!(p_anc_writer)?;

                    // Write to VCF
                    match est_result.modified_record {
                        Some(modified) => {
                            vcf_writer.write_variant_record(&header, &modified)?;
                        }
                        None => {
                            vcf_writer.write_record(&header, &record)?;
                        }
                    }
                }

                let query_time = total_pol_time.elapsed();
                info!("Time to polarize variants: {:?}", query_time);
            } else {
                info!("Time to polarize variants: {:?}", query_time);
            }
        }
>>>>>>> Stashed changes
        Commands::DebugIndex { path } => {
            let _index = BinningIndex::open(&path)?;
            todo!()
        }
    }

    Ok(())
}

// Also converts from user-space 1-based right inclusive to coder space
// 0-based right exclusive interval format.
fn parse_range(range: &str) -> Result<(&str, u32, u32), Box<dyn std::error::Error>> {
    let parts: Vec<&str> = range.split(':').collect();
    if parts.len() != 2 {
        return Err("Invalid range format. Expected seqname:start-end.".into());
    }

    let seqname = parts[0];
    let coords: Vec<&str> = parts[1].split('-').collect();
    if coords.len() != 2 {
        return Err("Invalid range format. Expected start-end.".into());
    }

    let start: u32 = coords[0]
        .parse()
        .map_err(|e| format!("Invalid start coordinate (erorr kind: {}).", e))?;
    let end: u32 = coords[1]
        .parse()
        .map_err(|e| format!("Invalid end coordinate (erorr kind: {}).", e))?;

    // Convert to 0-based coordinates like in the query command
    let start = start
        .checked_sub(1)
        .ok_or("Start coordinate must be greater than 0")?;

    Ok((seqname, start, end))
}
<<<<<<< Updated upstream
=======

//fn parse_outgroups_ordered(s: &str) -> (Vec<String>, HashSet<String>) {
fn parse_outgroups_ordered(s: &str) -> Vec<String> {
    let mut seen = HashSet::new();
    let mut names = Vec::new();

    for raw in s.split(',').map(|x| x.trim()).filter(|x| !x.is_empty()) {
        if seen.insert(raw.to_string()) {
            names.push(raw.to_string());
        }
    }
    // membership set for fast contains checks
    //let set = names.iter().cloned().collect::<HashSet<_>>();
    //(names,set)
    names
}

fn coord_vector_from_alignment(seq: &str, start: u32, size: u32) -> Vec<i32> {
    let mut out: Vec<i32> = Vec::with_capacity(seq.len());
    let mut pos: u32 = start;
    let mut n_bases: u32 = 0;

    for ch in seq.chars() {
        if ch == '-' {
            out.push(-1);
        } else {
            out.push(pos as i32);
            pos += 1;
            n_bases += 1;
        }
    }

    // Optional sanity check: ungapped bases should match `size`
    assert!(
        n_bases == size,
        "Expected {} ungapped bases, saw {}",
        size,
        n_bases
    );

    // Optional: pos should be start + size (exclusive end)
    assert!(pos == start + size);

    out
}
>>>>>>> Stashed changes
