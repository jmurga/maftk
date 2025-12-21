// main.rs
use clap::Parser;
use hgindex::BinningIndex;
use maftk::binary::{
    calc_block_statistics, convert_to_binary, convert_to_binary_glob, print_alignments,
    print_block_statistics, query_alignments,query_alignments_gapless, query_snp_index
};
use maftk::binary::{stats_command_range, stats_command_ranges,BlockCache,MafBlock,SpeciesDictionary};
use maftk::io::{MafReader, InputStream,OutputStream};
use maftk::polarize::{fit_substitution_model,fit_usfs_minor_count,posterior_ancestral_per_site,parsimony_ancestral,base_to_index,base_to_states,base_to_counts,Base,PolarizationMethod,ConfigKey,CollectedData,ConfigRow,PosKey,
};

use polars::io::csv::write::CsvWriter;
use polars::io::SerWriter;
use std::collections::HashSet;
use std::fs::create_dir_all;
use std::fs::{File,OpenOptions};
use std::io::{Read, Write, BufWriter};
use std::path::{Path, PathBuf};
use tracing::{info,warn,error};

use csv::ReaderBuilder;

use hgindex::{GenomicDataStore};
use std::time::Instant;

use noodles_vcf as vcf;
use noodles_vcf::variant::io::Write as VariantWriter;
use vcf::variant::record::AlternateBases;
use vcf::variant::record::info::field::{Value};
use vcf::variant::record::info::field::value::Array;


use rand::{rng};
use rand::Rng;
use smallvec::SmallVec;


//################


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
        #[arg(
            value_name = "chr17:7661779-7687538",
            required_unless_present_any = ["snps"],
            conflicts_with_all = ["snps"]
        )]
        region: Option<String>,

        /// Input BED file for batch region queries
        #[arg(
            long,
            value_name = "regions.bed",
            required_unless_present_any = ["region"],
            conflicts_with_all = ["region"]
        )]
        snps: Option<PathBuf>,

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
        #[arg(short, long, conflicts_with_all = ["intersect"])]
        intersect_only: bool,

        /// Only consider intersecting region only
        #[arg(short, long, conflicts_with_all = ["intersect_only"])]
        intersect: bool,

        /// Output TSV file
        #[arg(short, long, value_name = "snps.tsv.gz", default_value_os = "snps.tsv.gz", conflicts_with_all = ["intersect_only"])]
        output: Option<PathBuf>,

        /// Output (if --output-dir set) or print statistics of alignments only
        /// (not actual alignments).
        #[arg(short, long)]
        stats: bool,

        /// Show all pairwise alignments with --print-stats, not just
        /// the pairwise statistics with the reference species/source.
        #[arg(short, long)]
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

        /// Input BED file contaning SNPs coordinates to polarize
        #[arg(
            long,
            value_name = "snps.bed",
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
    /// Polarize a VCF querying outgroup alleles from MAF file using est-sfs.
    ///
    /// A refactored version of est-sfs (https://doi.org/10.1534/genetics.118.301120) is used to obtain ancestral
    /// probabilities on major and minor alleles by fitting Jukes-Cantor (jc), Kimura two-parameter (kimura) or
    /// a six symmetrical rates (r6) substitution model. If `--method parsimony` is used, the tool skips model 
    /// fitting and only polarizes sites where all observed outgroup alleles agrees.
    Polarize{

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
            snps,
            data_dir,
            output_dir,
            no_color,
            intersect_only,
            intersect,
            output,
            stats,
            all_pairwise,
        } => {

            if let Some(region_str) = region {
                // Handle single range case
                let (chromosome, start, end) = parse_range(&region_str)?;

                let (blocks, species_dict) = if intersect_only{
                    query_alignments(&data_dir, chromosome, start, end, intersect_only)?
                } else if intersect{query_alignments_gapless(&data_dir, chromosome, start, end, intersect)?
                } else{
                    query_alignments(&data_dir, chromosome, start, end, intersect_only)?
                };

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
                    //We print to screen rather than write to FASTA directory.
                    print_alignments(blocks, &species_dict, !no_color);
                }
            } else if let Some(ranges_path) = snps {

                let input_stream = InputStream::new(&ranges_path);
                let stream = input_stream.reader()?;
                let boxed_reader: Box<dyn Read> = Box::new(stream);

                let mut reader = ReaderBuilder::new()
                    .comment(Some(b'#'))
                    .delimiter(b'\t')
                    .has_headers(false)
                    .from_reader(boxed_reader);

                // Get the overlapping alignment blocks
                let mut store = GenomicDataStore::<MafBlock>::open(&data_dir, None)?;

                let species_dict: SpeciesDictionary = store
                    .metadata()
                    .expect("Invalid metadata.");
                let num_species = species_dict.len();

                println!("{}",num_species);

                let mut species_names: Vec<String> = vec![String::new();num_species];
                for idx in 0..num_species {
                    species_names[idx] = species_dict.get_species(idx as u32).unwrap_or("unknown").to_owned();
                }
                println!("{:?}",species_names);

                let output_path = output.expect("FATAL: Output path is required but was not provided.");
                let mut out = OutputStream::new(Some(&output_path)).writer()?;

                let num_species = species_dict.len() as usize;

                // Get species column names
                /*let species_col_names: Vec<String> = (0..num_species)
                    .map(|sp_idx| {
                        species_dict.get_species(sp_idx as u32)
                            .unwrap_or("unknown")
                            .to_string()
                    })
                    .collect();*/


                // Initialize base column vectors
                // We use a Vec of Vecs, the outer Vec corresponds to the species index
                //let bases_col_data: Vec<Vec<String>> =
                    //(0..num_species).map(|_| Vec::new()).collect();

                // write header
                write!(out, "ref_contig\tref_pos")?;
                for sp_idx in 0..species_dict.len() {
                    let name = species_dict.get_species(sp_idx as u32).unwrap_or("unknown");
                    write!(out, "\t{}", name)?;
                }
                writeln!(out)?;

                let mut block_cache = BlockCache::new(1);

                // iterate SNPs
                for result in reader.records() {
                    let record = result?;
                    let chrom = record.get(0).ok_or("Missing chromosome")?;
                    let start: u32 = record.get(1).ok_or("Missing start coordinate")?.parse()?;
                    let end:   u32 = record.get(2).ok_or("Missing end coordinate")?.parse()?;

                    let blocks: &[MafBlock] = store.get_overlapping(chrom, start, end)?;


                    if blocks.is_empty() {
                        continue;
                    }

                    // Assuming a SNP will not match more than 1 block
                    let block: &MafBlock = blocks.first().expect("expected at least one block");

                    // map genomic pos to alignment column
                    let col_idx = match query_snp_index(&block, &mut block_cache, start) {
                        Ok(res) => res,
                        Err(_) => continue, // fall back or log
                    };


                    let sequences = block_cache.get_or_insert(block)?;

                    // Bases for all species in block order
                    // One base per species for this SNP row, default "N"
                    let mut row_bases = vec!["N".to_string(); num_species];
                    // Fill in the species that actually appear in this block
                    for (meta, seq) in block.sequence_metadata.iter().zip(sequences.iter()) {
                        let idx  = meta.species_idx as usize;

                        let base = seq.chars().nth(col_idx).unwrap_or('N');
                        row_bases[idx] = base.to_string();
                    }


                    // ref contigs and pos values
                    /*ref_contig_col.push(chrom.to_string());
                    ref_pos_col.push(start);
                    // iter bases to each specie vector
                    for (idx, base_char) in row_bases.into_iter().enumerate() {
                        // base_char is a char, convert to String for the Polars Series
                        bases_col_data[idx].push(base_char.to_string());
                    }*/
                    // inside SNP loop, after you've built row_bases:
                    write!(out, "{}\t{}", chrom, start)?;
                    for base in &row_bases {
                        write!(out, "\t{}", base)?;
                    }
                    writeln!(out)?;
                    // println!("{} {} {:?}",chrom, start,row_bases);
                }

                // Fix columns
                /*let mut all_series: Vec<Column> = Vec::with_capacity(2 + num_species);

                // Vector as columns
                all_series.push(Column::new("ref_contig".into(), ref_contig_col));
                all_series.push(Column::new("ref_pos".into(), ref_pos_col));

                // species bases columns
                for (col_name, data_vec) in species_col_names.into_iter().zip(bases_col_data.into_iter()) {
                    all_series.push(Column::new((&col_name).into(), data_vec));
                }

                // Create and return the DataFrame
                let mut df = DataFrame::new(all_series)?;

                let file = File::create(&output_path)?;
                let buf = BufWriter::new(file);
                let mut writer = CsvWriter::new(buf);

                writer
                    .include_header(true)
                    .finish(&mut df)?;

                println!("{:?}", df);*/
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
        Commands::Polarize{
            data_dir,
            vcf,
            outgroup,
            method,
            nrandom,
            //output
        } =>{


            let vcf_out: PathBuf = {
                let vcf_name = &mut vcf.clone();
                let fname = vcf_name.file_name().unwrap().to_string_lossy();
                let base = fname.strip_suffix(".vcf.gz").unwrap();
                vcf_name.set_file_name(format!("{base}.polarized.vcf.gz"));
                vcf_name.to_path_buf()
            };


            match method {
                Some(m) => {
                    info!("Running {:?} polarization. Polarized alleles will be written at {:?}", m, &vcf_out);
                }
                None => {
                    error!("No polarization method selected");
                }
            }


            let outgroup_names = parse_outgroups_ordered(&outgroup);
            let n_outgroup = outgroup_names.len();

            // Phase 1 collector for JC/K2/R6
            let mut collected = CollectedData::default();

            // Get the overlapping alignment blocks
            let mut store = GenomicDataStore::<MafBlock>::open(&data_dir, None)?;

            let species_dict: SpeciesDictionary = store
                .metadata()
                .expect("Invalid metadata.");
            let num_species = species_dict.len();

            let mut species_names: Vec<String> = vec![String::new();num_species];
            for idx in 0..num_species {
                species_names[idx] = species_dict.get_species(idx as u32).unwrap_or("unknown").to_owned();
            }


            // write tsv
            /*let output_path = output.expect("FATAL: Output path is required but was not provided.");
            let mut out = OutputStream::new(Some(&output_path)).writer()?;
            write!(out, "ref_contig\tref_pos")?;
            for sp_idx in 0..species_dict.len() {
                let name = species_dict.get_species(sp_idx as u32).unwrap_or("unknown");
                write!(out, "\t{}", name)?;
            }
            writeln!(out)?;*/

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
            info!("Time to count variants: {:?}",query_time);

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
                    .open(&est_sfs_out)?
            );


            let report_every: usize = if total_variants > 1_000_000 {
                1_000_000
            }else if total_variants >= 100_000 {
                100_000
            } else {
                10_000
            };

            let total_time = Instant::now();
            let mut processed:usize = 0;
            let mut positions_to_polarize: HashSet<PosKey> = HashSet::new();

            let polarizig_msg = match method {
                Some(PolarizationMethod::Parsimony) => "Polarizing",
                _ => "Collecting",
            };
            info!("{} variants 0/{}",polarizig_msg, total_variants);
            for row in reader.records() {
                let record = row?;
                processed += 1;

                if processed % report_every == 0 || processed == total_variants {
  
                    info!("{} variants {}/{}", polarizig_msg, processed, total_variants);
                }


                let chrom = record.reference_sequence_name().to_string();

                let end: u32 = record.variant_start().map_or(0, |res_p| res_p.map_or(0, |p| p.get() as u32));
                let start:u32 = end - 1;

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

                if block.sequence_metadata.len() < n_outgroup{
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

                // Fill in the species that actually appear in this block
                for (meta, seq) in block.sequence_metadata.iter().zip(sequences.iter()) {
                    // println!("{:?}", meta);
                    let idx  = meta.species_idx as usize;
                    let base = seq.chars().nth(col_idx).unwrap_or('N');
                    row_bases[idx] = base.to_string();
                }

                if let Some(PolarizationMethod::Parsimony) = method {
                    //Parsimony if outgroup do not have same allele continue
                    let mut outgroup_aa = HashSet::new();
                    for name in &outgroup_names {
                        if let Some(idx) = species_dict.get_index(name) {
                            outgroup_aa.insert(row_bases[idx as usize].clone());
                        }
                    }

                    if outgroup_aa.len() > 1{
                       continue
                    }else{
                        let polarized = parsimony_ancestral(
                            &header,
                            &record,
                            &outgroup_aa,
                            ac, af, an,
                            &ref_allel,
                            &alt_allel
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
                    
                    
                }else {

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
                            let base_char = row_bases[idx as usize]
                                .chars()
                                .next()
                                .unwrap_or('N');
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
                        ingroup_counts[0],
                        ingroup_counts[1],
                        ingroup_counts[2],
                        ingroup_counts[3]
                    )?;

                    // Outgroup counts
                    for b in &out_bases {
                        let c = base_to_counts(*b);
                        write!(
                            est_writer,
                            "\t{},{},{},{}",
                            c[0], c[1], c[2], c[3]
                        )?;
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
                    positions_to_polarize.insert(PosKey { chrom: chrom.clone(), pos: end.clone() });
                }

                // inside SNP loop, after you've built row_bases:
                /*write!(out, "{}\t{}", chrom, end)?;
                for base in &row_bases {
                    write!(out, "\t{}", base)?;
                }
                writeln!(out)?;*/

            }

            let query_time = total_time.elapsed();
            let total_pol_time = Instant::now();

            if !matches!(method, Some(PolarizationMethod::Parsimony)) {
                info!("Time to collected {} total sites: {:?} ({} unique configs)", &collected.n_sites_total, query_time, collected.configs.len());

                /*let total_time = Instant::now();*/
                
                let mut variant_configs: Vec<ConfigRow> = Vec::with_capacity(collected.configs.len());
                for (k, m) in collected.configs.iter() {

                    let minor_state: i16 = if k.n_major == k.n_total { -1 } else { k.minor as i16 };

                    let outgroup_counts: SmallVec<[i8; 8]> = base_to_states(&k.outgroups);
                    let major_state = k.major as i16;
                    let v = ConfigRow {
                        major: major_state,
                        minor: minor_state,
                        n_major: k.n_major,
                        n_total: k.n_total,
                        outgroups: outgroup_counts,
                        multiplicity: *m
                    };

                    variant_configs.push(v);
                }
                /*let query_time = total_time.elapsed();
                info!("Time collect configs: {:?}",query_time);*/

                let total_time = Instant::now();
                //let nrandom = 10;
                let seed: u64 = rng().random();
                let fit = fit_substitution_model(variant_configs.clone(), n_outgroup, method.unwrap_or(PolarizationMethod::Kimura), nrandom, seed)
                    .expect("Stage 1 fit failed");

                let k_str = fit.branch_k.iter()
                    .map(|v| format!("{:.4}", v))
                    .collect::<Vec<_>>()
                    .join(", ");

                let r6_str = fit.r6_rates
                    .map(|rates| rates.iter().map(|v| format!("{:.4}", v)).collect::<Vec<_>>().join(", "))
                    .unwrap_or_else(|| "None".to_string());

                info!("Stage 1 fit: method={:?} n_outgroups={}\n\tNLL = {}\n\tk   = {:.4}\n\tK     = [{}]\n\tr6    = [{}]", fit.method, fit.n_outgroups, fit.nll, fit.kappa.unwrap_or(0.0),k_str,r6_str);
                /*info!("  NLL = {}", fit.nll);
                info!("  k   = {:.4}", fit.kappa.unwrap_or(0.0));
                info!("  K     = [{}]", k_str);
                info!("  r6    = [{}]", r6_str);*/
                let query_time = total_time.elapsed();
                info!("Time fit rates: {:?}",query_time);

                let total_time = Instant::now();
                let stage2 = fit_usfs_minor_count(
                    &variant_configs,
                    n_outgroup,
                    &fit,        // Stage1Fit
                    100,         // max_iter
                    1e-10,       // tol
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
                writeln!(usfs_writer,"dac,sfs")?;
                for (i,s) in stage2.expected_derived_counts.iter().enumerate(){
                   writeln!(usfs_writer, "{:?},{:?}",i,s)?;
                }
                let query_time = total_time.elapsed();
                info!("Time to estimate uSFS: {:?}",query_time);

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

                let mut processed:usize = 1;
                let variants_to_polarize = positions_to_polarize.len();
                for row in reader.records() {

                    let record = row?;
                    let chrom = record.reference_sequence_name().to_string();
                    let end: u32 = record.variant_start()
                        .and_then(|res_p| res_p.ok())
                        .map(|p| p.get() as u32)
                        .unwrap_or(0);
                    let start:u32 = end -1;
                    
                    if !positions_to_polarize.contains(&PosKey { chrom: chrom.clone(), pos: end }) {
                        continue;
                    }

                    processed += 1;
                    if processed % report_every == 0 || processed == variants_to_polarize {
                        info!("Polarizing variants {}/{}", processed, variants_to_polarize);
                    }

                    // 4. Extract AC/AN from VCF
                    let info = record.info();

                    let an:i32 = match info.get(&header, "AN") {
                        Some(Ok(Some(Value::Integer(v)))) if v >= 0 => v as i32,
                        _ => 0,
                    };
                    let ac:i32 = match info.get(&header, "AC") {
                        Some(Ok(Some(Value::Array(Array::Integer(values))))) => {
                            values.iter().next().and_then(|v| v.ok().flatten()).map(|v| v as i32).unwrap_or(0)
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


                    // 6. Polarization Logic
                    let ref_allel = record.reference_bases().to_string();

                    let alt_allel = record.alternate_bases().iter().next()
                        .and_then(|b| b.ok()).map(|b| b.to_string()).unwrap_or_else(|| "N".to_string());


                    // Get MAF Alignment Sequences
                    let blocks = store.get_overlapping(&chrom, start, end)
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::Other, e.to_string()))?;

                    let block: &MafBlock = blocks.first().expect("expected at least one block");

                    if block.sequence_metadata.len() < n_outgroup{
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
                        &header,
                        &record,
                        //&chrom,
                        //end,
                        ac,
                        af,
                        an,
                        &ref_allel,
                        &alt_allel,
                        out_bases,
                        &fit,
                        &stage2,
                    )?;
                    _i +=1;
                    write!(p_anc_writer, "{} {} {} {:.6} ", _i, chrom, end, est_result.p_major_anc)?;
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
                info!("Time to polarize variants: {:?}",query_time);

            }else{
                info!("Time to polarize variants: {:?}",query_time);
            }

        }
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

// fn compute_poisson_vec(k: f64, ind: usize, max_mutations: usize, n_outgroup: usize) -> Vec<Vec<f64>> {
//     // Rows: max_mutations + 1, Columns: n_outgroup * 2
//     let mut poiss_p = vec![vec![0.0; 2 * n_outgroup - 1]; max_mutations + 1];

//     // poiss_p[0][ind] = exp(-k)
//     poiss_p[0][ind] = (-k).exp();

//     for i in 1..=max_mutations {
//         poiss_p[i][ind] = poiss_p[i - 1][ind] * k / (i as f64);
//     }

//     return poiss_p
// }

// fn set_up_random_starting_values(n_branch:usize,n_outgroup:usize) -> (Vec<f64>, f64, Vec<f64>){

//     // Init values for JC, Kimura and R6 models
//     let mut k_est:Vec<f64> = vec![0.0;n_branch];
//     for val in k_est.iter_mut() {
//         *val = rand::rng().gen::<f64>() * 0.2
//     }

//     let kappa:f64 = rand::rng().gen::<f64>() * 10.0;

//     let mut r6_param = vec![0.0; 6];
//     let mut sum: f64 = 0.0;
//     for val in r6_param.iter_mut() {
//         *val = rand::rng().gen::<f64>();
//         sum += *val;
//     }

//     r6_param.iter_mut().take(6).for_each(|v| *v /= sum);

//     return(k_est, kappa, r6_param)
// }

//     // for (j = 1; j <= 100; j++) {
//     //   maxlogl = dolik_wrt_k_kappa_rate6_gsl(k_est, kappa, n_branch, r6_parm);
//     //   random_start_ml[i - 1] = maxlogl;
//     //   if (verbose) printf("maxlogl %lf\n", maxlogl);
//     //   if (j != 1) {
//     //     diff_log_l = maxlogl - prev_log_l;
//     //     //          printf("diff_log_l %lf\n", diff_log_l); monitorinput();
//     //     prev_log_l = maxlogl;
//     //     if (diff_log_l < 0.01) {
//     //       if (verbose) printf("diff_log_l %lf prev_log_l %lf maxlogl %lf - breaking\n",
//     //         diff_log_l, prev_log_l, maxlogl);
//     //       //               monitorinput();
//     //       random_start_ml[i - 1] = maxlogl;
//     //       break;
//     //     }
//     //   } else {
//     //     prev_log_l = maxlogl;
//     //   }
//     //   //         monitorinput();
//     // }

// pub fn nll_jc_given_k(
//     configs: &[ConfigRow],
//     n_outgroups: usize,
//     ks: &[f64],
// ) -> f64 {
//     let op = Stage1Op {
//         configs: std::sync::Arc::new(configs.to_vec()),
//         n_outgroups,
//         method: PolarizationMethod::JC,
//         k_max: 1e-5, k_max: 10.0,
//         kappa_min: 1e-3, kappa_max: 1e3,
//     };

//     let cache = op.build_cache(ks, None);
//     let ln2 = 2.0f64.ln();

//     let mut nll = 0.0;
//     for v in op.configs.iter() {
//         if v.outgroups.len() != n_outgroups { continue; }
//         let lp_major = op.log_p_config(v.major, &v.outgroups, &cache);
//         let lp_minor = op.log_p_config(v.minor, &v.outgroups, &cache);
//         let lp_site = Stage1Op::logsumexp2(lp_major, lp_minor) - ln2;

//         if !lp_site.is_finite() { return 1e300; }
//         nll -= (v.multiplicity as f64) * lp_site;
//     }
//     nll
// }
/*
fn nll_jc_given_k(configs: &[ConfigRow], n_outgroups: usize, ks: &[f64]) -> f64 {
    let op = Stage1Op {
        configs: std::sync::Arc::new(configs.to_vec()),
        n_outgroups,
        method: PolarizationMethod::JC,
        kappa_min: 1e-3,
        kappa_max: 1e3,
        k_max: 1e-4,
        k_max: 10.0,
    };
    let cache = op.build_cache(ks, None);

    let ln2 = 2.0f64.ln();
    let mut nll = 0.0f64;

    for v in op.configs.iter() {
        if v.outgroups.len() != n_outgroups { continue; }
        let lp_major = op.log_p_config_c_style(v.major, &v.outgroups, &cache);
        let lp_minor = op.log_p_config_c_style(v.minor, &v.outgroups, &cache);
        let lp_site  = Stage1Op::logsumexp2(lp_major, lp_minor) - ln2;
        nll -= (v.multiplicity as f64) * lp_site;
    }
    nll
}

// Heap's algorithm for permutations
fn permute_heap(a: &mut [usize], n: usize, out: &mut Vec<Vec<usize>>) {
    if n == 1 {
        out.push(a.to_vec());
        return;
    }
    for i in 0..n {
        permute_heap(a, n - 1, out);
        if n % 2 == 0 {
            a.swap(i, n - 1);
        } else {
            a.swap(0, n - 1);
        }
    }
}

fn best_k_permutation_against_rust(
    configs: &[ConfigRow],
    n_outgroups: usize,
    ks_python: &[f64],
) {
    let mut idx = vec![0usize, 1, 2, 3, 4];
    let mut perms = Vec::new();
    let len = idx.len();
    permute_heap(&mut idx, len, &mut perms);
    //permute_heap(&mut idx, idx.len(), &mut perms);

    let mut best = (f64::INFINITY, vec![0usize; 5], vec![0.0f64; 5]);

    for p in perms {
        let mut ks = vec![0.0; 5];
        for (i, &pi) in p.iter().enumerate() {
            ks[i] = ks_python[pi];
        }
        let nll = nll_jc_given_k(configs, n_outgroups, &ks);
        if nll < best.0 {
            best = (nll, p.clone(), ks);
        }
    }

    eprintln!("Best permuted NLL = {}", best.0);
    eprintln!("Permutation (RustKi <- PythonKj): {:?}", best.1);
    eprintln!("Permuted Ks used in Rust order: {:?}", best.2);
}*/
