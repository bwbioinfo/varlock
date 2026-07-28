use std::{
    fs::{File, OpenOptions},
    io::{self, Read, Write},
    num::NonZeroUsize,
    path::PathBuf,
    thread,
};

mod add_sm_to_bam;
mod annotate;
mod call_targets;
mod fasta_prep;
mod filter;
mod intersect;
mod vcf;

use anyhow::{Context, Result};
use clap::{ArgAction, Args, Parser, Subcommand, ValueEnum};

#[cfg(feature = "wgpu")]
fn parse_nonzero_usize(value: &str) -> std::result::Result<usize, String> {
    let parsed = value
        .parse::<usize>()
        .map_err(|_| format!("invalid integer: {value}"))?;
    if parsed > 0 {
        Ok(parsed)
    } else {
        Err("must be greater than 0".to_string())
    }
}

fn parse_fraction(value: &str) -> std::result::Result<f64, String> {
    let parsed = value
        .parse::<f64>()
        .map_err(|_| format!("invalid float: {value}"))?;
    if (0.0..=1.0).contains(&parsed) {
        Ok(parsed)
    } else {
        Err(format!("expected a value in [0.0, 1.0], got {parsed}"))
    }
}

#[derive(Parser, Debug)]
#[command(
    name = "varlock",
    about = "Variant calling from BAM alignments",
    version,
    propagate_version = true
)]
struct Cli {
    /// Increase logging verbosity (-v, -vv for more)
    #[arg(short, long, action = ArgAction::Count)]
    verbose: u8,

    /// Number of worker threads (default: available parallelism)
    #[arg(short = 't', long, value_name = "THREADS")]
    threads: Option<NonZeroUsize>,

    /// Mirror stderr logs to a file
    #[arg(long = "log-file", value_name = "FILE", global = true)]
    log_file: Option<PathBuf>,

    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Add or repair BAM read groups with SM tags and write a reindexed BAM
    AddSmToBam(AddSmToBamArgs),

    /// Call simple SNVs from BAMs against target regions (bgzipped VCF + index)
    CallTargets(CallTargetsArgs),

    /// Compatibility alias for GPU-accelerated call-targets (requires --features wgpu)
    #[cfg(feature = "wgpu")]
    CallTargetsGpu(CallTargetsGpuArgs),

    /// Annotate VCF records from VCF-like databases
    Annotate(AnnotateArgs),

    /// Filter VCF records using INFO predicates
    Filter(FilterArgs),

    /// Intersect or subtract variants across VCFs or sample groups
    Intersect(IntersectArgs),
}

#[derive(Args, Debug, Clone)]
pub struct AddSmToBamArgs {
    /// Input BAM path
    #[arg(short = 'i', long = "input", value_name = "BAM")]
    pub input: PathBuf,

    /// Output BAM path; must differ from input
    #[arg(short = 'o', long = "output", value_name = "BAM")]
    pub output: PathBuf,

    /// SM value for read groups that lack one (default: input BAM filename stem)
    #[arg(long = "sample", value_name = "SM")]
    pub sample: Option<String>,
}

#[derive(Args, Debug, Clone)]
pub struct AnnotateArgs {
    /// Input VCF path (plain or .gz)
    #[arg(short = 'i', long = "input", value_name = "VCF")]
    pub input: PathBuf,

    /// Annotation database as NAME=PATH; repeat for multiple databases
    #[arg(long = "database", value_name = "NAME=VCF", required = true)]
    pub databases: Vec<String>,

    /// Annotation mapping as NAME:SRC=DEST[,SRC=DEST]; repeat for multiple mappings
    #[arg(
        long = "annotation",
        value_name = "NAME:SRC=DEST[,SRC=DEST]",
        required = true
    )]
    pub annotations: Vec<String>,

    /// Output VCF.gz path
    #[arg(short = 'o', long = "output", value_name = "VCF_GZ")]
    pub output: PathBuf,

    /// Reference FASTA for reference-normalized annotation matching
    #[arg(short = 'r', long = "reference", value_name = "FASTA")]
    pub reference: Option<PathBuf>,

    /// Index type for VCF.gz output
    #[arg(long = "index-type", value_name = "TYPE", value_enum, default_value_t = IndexType::Csi)]
    pub index_type: IndexType,
}

#[derive(Args, Debug, Clone)]
pub struct FilterArgs {
    /// Input variant path (VCF by default; BCF requires --input-format bcf)
    #[arg(short = 'i', long = "input", value_name = "VARIANTS")]
    pub input: PathBuf,

    /// Output variant path (BGZF VCF by default; suffix does not select format)
    #[arg(short = 'o', long = "output", value_name = "VARIANTS")]
    pub output: PathBuf,

    /// Input encoding. BCF must be BGZF-compressed; VCF accepts plain or .gz
    #[arg(long, value_enum, default_value_t = VariantFormat::Vcf)]
    pub input_format: VariantFormat,

    /// Output encoding, always BGZF-compressed. BCF requires CSI, not TBI
    #[arg(long, value_enum, default_value_t = VariantFormat::Vcf)]
    pub output_format: VariantFormat,

    /// Require an INFO field to be present; repeat for multiple fields
    #[arg(long = "require-info", value_name = "FIELD")]
    pub require_info: Vec<String>,

    /// Exclude records where an INFO field is present; repeat for multiple fields
    #[arg(long = "exclude-info", value_name = "FIELD")]
    pub exclude_info: Vec<String>,

    /// Keep records where all numeric values in INFO FIELD are <= VALUE; repeatable
    #[arg(long = "max-info", value_name = "FIELD=VALUE")]
    pub max_info: Vec<String>,

    /// Keep records matching an INFO expression; repeatable and combined with AND
    #[arg(long = "expr", value_name = "EXPR")]
    pub expressions: Vec<String>,

    /// Define a sample group as NAME=SAMPLE[,SAMPLE...]; repeat for multiple groups
    #[arg(long = "sample-group", value_name = "NAME=SAMPLE[,SAMPLE...]")]
    pub sample_groups: Vec<String>,

    /// Keep records where SAMPLE genotype contains an alternate allele; repeatable
    #[arg(long = "sample-has-alt", value_name = "SAMPLE")]
    pub sample_has_alt: Vec<String>,

    /// Keep records where SAMPLE has exact FORMAT/GT value; repeatable
    #[arg(long = "sample-gt", value_name = "SAMPLE=GT")]
    pub sample_gt: Vec<String>,

    /// Keep records where SAMPLE has FORMAT/DP >= DP; repeatable
    #[arg(long = "sample-min-dp", value_name = "SAMPLE=DP")]
    pub sample_min_dp: Vec<String>,

    /// Keep records where any sample in GROUP has an alternate allele; repeatable
    #[arg(long = "group-any-has-alt", value_name = "GROUP")]
    pub group_any_has_alt: Vec<String>,

    /// Keep records where any sample in GROUP has exact FORMAT/GT value; repeatable
    #[arg(long = "group-any-gt", value_name = "GROUP=GT")]
    pub group_any_gt: Vec<String>,

    /// Keep records where every sample in GROUP has FORMAT/DP >= DP; repeatable
    #[arg(long = "group-all-min-dp", value_name = "GROUP=DP")]
    pub group_all_min_dp: Vec<String>,

    /// Index type for VCF.gz output
    #[arg(long = "index-type", value_name = "TYPE", value_enum, default_value_t = IndexType::Csi)]
    pub index_type: IndexType,
}

#[derive(Args, Debug, Clone)]
pub struct IntersectArgs {
    /// Left VCF path (plain or .gz)
    #[arg(long = "left", value_name = "VCF")]
    pub left: Option<PathBuf>,

    /// Right VCF path (plain or .gz)
    #[arg(long = "right", value_name = "VCF")]
    pub right: Option<PathBuf>,

    /// One-file multi-sample VCF path (plain or .gz)
    #[arg(long = "input", value_name = "VCF")]
    pub input: Option<PathBuf>,

    /// Left sample group for one-file mode, as SAMPLE[,SAMPLE...]
    #[arg(long = "left-samples", value_name = "SAMPLES")]
    pub left_samples: Option<String>,

    /// Right sample group for one-file mode, as SAMPLE[,SAMPLE...]
    #[arg(long = "right-samples", value_name = "SAMPLES")]
    pub right_samples: Option<String>,

    /// Named input set as NAME=VCF[:SAMPLE[,SAMPLE...]]; repeat for multi-set mode
    #[arg(long = "set", value_name = "NAME=VCF[:SAMPLES]")]
    pub sets: Vec<String>,

    /// Manifest with one set per line: NAME<TAB>VCF[<TAB>SAMPLE[,SAMPLE...]]
    #[arg(long = "set-manifest", value_name = "TSV")]
    pub set_manifest: Option<PathBuf>,

    /// Source set to emit records from in multi-set mode (default: first set)
    #[arg(long = "emit-set", value_name = "NAME")]
    pub emit_set: Option<String>,

    /// Reference FASTA for reference-normalized allele-key matching
    #[arg(short = 'r', long = "reference", value_name = "FASTA")]
    pub reference: Option<PathBuf>,

    /// Match variants by CHROM/POS only
    #[arg(long = "site-only")]
    pub site_only: bool,

    /// Require alternate genotype support when sample genotypes are available
    #[arg(long = "genotype-aware")]
    pub genotype_aware: bool,

    /// Set operation mode
    #[arg(long = "mode", value_name = "MODE", value_enum)]
    pub mode: IntersectMode,

    /// Output VCF.gz path
    #[arg(short = 'o', long = "output", value_name = "VCF_GZ")]
    pub output: PathBuf,

    /// Index type for VCF.gz output
    #[arg(long = "index-type", value_name = "TYPE", value_enum, default_value_t = IndexType::Csi)]
    pub index_type: IndexType,

    /// Set expression for multi-set modes, e.g. A-B with --mode set-diff
    #[arg(value_name = "SET_EXPR")]
    pub set_expr: Option<String>,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum IntersectMode {
    Shared,
    LeftOnly,
    RightOnly,
    AllShared,
    AnyShared,
    SetDiff,
}

#[cfg(feature = "wgpu")]
#[derive(Args, Debug, Clone)]
pub struct CallTargetsGpuArgs {
    #[command(flatten)]
    pub call: CallTargetsArgs,
}

#[cfg(feature = "wgpu")]
#[derive(Args, Debug, Clone, Default)]
pub struct GpuArgs {
    /// Force the CPU call-targets path instead of trying GPU acceleration
    #[arg(
        long = "cpu",
        conflicts_with_all = [
            "gpu_list",
            "gpu_indices",
            "gpu_name",
            "require_gpu",
            "gpu_backend",
            "matrix_budget_mib",
            "max_obs_upload",
            "obs_flush_threshold"
        ]
    )]
    pub cpu: bool,

    /// List compatible GPU adapters and exit
    #[arg(long = "gpu-list")]
    pub gpu_list: bool,

    /// Select GPU adapter by zero-based index from --gpu-list; repeat for future multi-GPU use
    #[arg(long = "gpu-index", value_name = "INDEX", conflicts_with = "gpu_name")]
    pub gpu_indices: Vec<usize>,

    /// Select GPU adapter by case-insensitive name substring
    #[arg(long = "gpu-name", value_name = "SUBSTRING")]
    pub gpu_name: Option<String>,

    /// Require a GPU instead of falling back to the CPU call-targets path
    #[arg(long = "require-gpu")]
    pub require_gpu: bool,

    /// wgpu backend selection
    #[arg(long = "gpu-backend", value_enum, default_value_t = GpuBackend::All)]
    pub gpu_backend: GpuBackend,

    /// Override GPU count-matrix budget in MiB (default: auto per GPU tier;
    /// capped by adapter max_storage_buffer_binding_size)
    #[arg(long = "matrix-budget-mib", value_name = "MIB", value_parser = parse_nonzero_usize)]
    pub matrix_budget_mib: Option<usize>,

    /// Override max observations per GPU kernel dispatch (default: auto per GPU tier;
    /// capped by adapter binding and workgroup limits)
    #[arg(long = "max-obs-upload", value_name = "COUNT", value_parser = parse_nonzero_usize)]
    pub max_obs_upload: Option<usize>,

    /// Override the observation flush threshold for no-target streaming (default: equals
    /// effective max-obs-upload; reduce to lower peak RAM at the cost of more GPU dispatches)
    #[arg(long = "obs-flush-threshold", value_name = "COUNT", value_parser = parse_nonzero_usize)]
    pub obs_flush_threshold: Option<usize>,
}

#[cfg(feature = "wgpu")]
#[derive(Clone, Copy, Debug, Default, ValueEnum)]
pub enum GpuBackend {
    #[default]
    All,
    Vulkan,
    Metal,
    Dx12,
    Gl,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, ValueEnum)]
pub enum SplitBy {
    /// Merge BAM read groups with the same SM tag.
    #[default]
    Sm,
    /// Write one sample column for each input BAM read group.
    Rg,
    /// Write one sample column for each input BAM.
    File,
}

#[derive(Args, Debug, Clone)]
pub struct CallTargetsArgs {
    /// BAM input paths (files or directories; directories are searched recursively)
    #[arg(
        short = 'i',
        long = "input",
        value_name = "PATH",
        conflicts_with = "bamlist"
    )]
    pub inputs: Vec<PathBuf>,

    /// File with one BAM path per line
    #[arg(long = "bamlist", value_name = "FILE")]
    pub bamlist: Option<PathBuf>,

    /// Reference FASTA path (plain or bgzipped; index created automatically if missing)
    #[arg(short = 'r', long = "reference", value_name = "FASTA")]
    pub reference: Option<PathBuf>,

    /// BED file of target intervals (0-based, half-open); omit to call all covered positions
    #[arg(short = 'T', long = "targets", value_name = "BED")]
    pub targets: Option<PathBuf>,

    /// Output VCF.gz path (default: derived from first input basename)
    #[arg(short = 'o', long = "output", value_name = "VCF_GZ")]
    pub output: Option<PathBuf>,

    /// Read-group to sample mapping TSV with RG and SM headers
    #[arg(long = "rg-map", value_name = "FILE")]
    pub rg_map: Option<PathBuf>,

    /// Assign VCF sample columns by BAM SM tags, input BAM, or input-local read group
    #[arg(long = "split-by", value_name = "MODE", value_enum, default_value_t = SplitBy::Sm)]
    pub split_by: SplitBy,

    #[cfg(feature = "wgpu")]
    #[command(flatten)]
    pub gpu: GpuArgs,

    /// Index type for VCF.gz output
    #[arg(long = "index-type", value_name = "TYPE", value_enum, default_value_t = IndexType::Csi)]
    pub index_type: IndexType,

    /// Minimum mapping quality (0-60)
    #[arg(
        long = "min-mapq",
        value_name = "MAPQ",
        default_value_t = 20u8,
        value_parser = clap::value_parser!(u8).range(0..=60)
    )]
    pub min_mapq: u8,

    /// Minimum base quality (0-60)
    #[arg(
        long = "min-baseq",
        value_name = "BASEQ",
        default_value_t = 20u8,
        value_parser = clap::value_parser!(u8).range(0..=60)
    )]
    pub min_baseq: u8,

    /// Minimum total alt count across all samples
    #[arg(long = "min-alt-count", value_name = "COUNT", default_value_t = 1u32)]
    pub min_alt_count: u32,

    /// Minimum alt allele fraction across all samples (0.0-1.0)
    #[arg(
        long = "min-alt-fraction",
        value_name = "FRACTION",
        default_value_t = 0.0,
        value_parser = parse_fraction
    )]
    pub min_alt_fraction: f64,

    /// Do not emit CIGAR-derived insertion and deletion calls
    #[arg(long, conflicts_with = "indels_only")]
    pub no_indels: bool,

    /// Emit only CIGAR-derived insertion and deletion calls
    #[arg(long, conflicts_with = "no_indels")]
    pub indels_only: bool,

    /// Enable paired calling with tumor and normal sample names: tumor=S,normal=S
    #[arg(long = "pair", value_name = "tumor=S,normal=S")]
    pub pair: Option<String>,

    /// Paired mode tumor minimum alt count
    #[arg(
        long = "tumor-min-alt-count",
        value_name = "COUNT",
        default_value_t = 1u32
    )]
    pub tumor_min_alt_count: u32,

    /// Paired mode tumor minimum alt allele fraction (0.0-1.0)
    #[arg(
        long = "tumor-min-alt-fraction",
        value_name = "FRACTION",
        default_value_t = 0.0,
        value_parser = parse_fraction
    )]
    pub tumor_min_alt_fraction: f64,

    /// Paired mode normal maximum alt count
    #[arg(
        long = "normal-max-alt-count",
        value_name = "COUNT",
        default_value_t = 0u32
    )]
    pub normal_max_alt_count: u32,

    /// Paired mode normal maximum alt allele fraction (0.0-1.0)
    #[arg(
        long = "normal-max-alt-fraction",
        value_name = "FRACTION",
        default_value_t = 0.0,
        value_parser = parse_fraction
    )]
    pub normal_max_alt_fraction: f64,

    /// Paired mode optional minimum normal depth
    #[arg(long = "normal-min-depth", value_name = "DP")]
    pub normal_min_depth: Option<u32>,

    /// Maximum read depth per sample at a site
    #[arg(long = "max-depth", value_name = "DP", default_value_t = 100_000u32)]
    pub max_depth: u32,
}

impl CallTargetsArgs {
    pub(crate) fn emit_snvs(&self) -> bool {
        !self.indels_only
    }

    pub(crate) fn emit_indels(&self) -> bool {
        !self.no_indels
    }
}

#[derive(Clone, Copy, Debug, ValueEnum)]
pub enum IndexType {
    Csi,
    Tbi,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum VariantFormat {
    Vcf,
    Bcf,
}

pub struct ExecutionContext {
    pub verbose: u8,
    pub threads: usize,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    #[cfg(unix)]
    let _stderr_tee = cli.log_file.as_deref().map(init_stderr_tee).transpose()?;
    let threads = cli
        .threads
        .map(NonZeroUsize::get)
        .or_else(|| thread::available_parallelism().ok().map(NonZeroUsize::get))
        .context("unable to determine available parallelism")?;

    let ctx = ExecutionContext {
        verbose: cli.verbose,
        threads,
    };

    match cli.command {
        Command::AddSmToBam(args) => add_sm_to_bam::run(args, &ctx),
        Command::CallTargets(args) => call_targets::run(args, &ctx),
        #[cfg(feature = "wgpu")]
        Command::CallTargetsGpu(args) => call_targets::run(args.call, &ctx),
        Command::Annotate(args) => annotate::run(args, &ctx),
        Command::Filter(args) => filter::run(args, &ctx),
        Command::Intersect(args) => intersect::run(args, &ctx),
    }
}

pub(crate) fn log_verbose(ctx: &ExecutionContext, message: String) {
    if ctx.verbose > 0 {
        eprintln!("{}", message);
    }
}

#[cfg(unix)]
struct StderrTeeGuard {
    saved_stderr_fd: i32,
    join_handle: Option<thread::JoinHandle<()>>,
}

#[cfg(unix)]
impl Drop for StderrTeeGuard {
    fn drop(&mut self) {
        unsafe {
            let _ = libc::dup2(self.saved_stderr_fd, libc::STDERR_FILENO);
            let _ = libc::close(self.saved_stderr_fd);
        }
        if let Some(handle) = self.join_handle.take() {
            let _ = handle.join();
        }
    }
}

#[cfg(unix)]
fn init_stderr_tee(path: &std::path::Path) -> Result<StderrTeeGuard> {
    use std::os::fd::FromRawFd;

    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent)
            .with_context(|| format!("failed to create log directory {}", parent.display()))?;
    }

    let log_file = OpenOptions::new()
        .create(true)
        .truncate(true)
        .write(true)
        .open(path)
        .with_context(|| format!("failed to open log file {}", path.display()))?;

    let mut fds = [0i32; 2];
    if unsafe { libc::pipe(fds.as_mut_ptr()) } != 0 {
        return Err(io::Error::last_os_error()).context("failed to create stderr pipe");
    }
    let read_fd = fds[0];
    let write_fd = fds[1];

    let saved_stderr_fd = unsafe { libc::dup(libc::STDERR_FILENO) };
    if saved_stderr_fd < 0 {
        unsafe {
            let _ = libc::close(read_fd);
            let _ = libc::close(write_fd);
        }
        return Err(io::Error::last_os_error()).context("failed to duplicate stderr fd");
    }

    let thread_stderr_fd = unsafe { libc::dup(saved_stderr_fd) };
    if thread_stderr_fd < 0 {
        unsafe {
            let _ = libc::close(read_fd);
            let _ = libc::close(write_fd);
            let _ = libc::close(saved_stderr_fd);
        }
        return Err(io::Error::last_os_error()).context("failed to duplicate stderr fd");
    }

    if unsafe { libc::dup2(write_fd, libc::STDERR_FILENO) } < 0 {
        unsafe {
            let _ = libc::close(read_fd);
            let _ = libc::close(write_fd);
            let _ = libc::close(saved_stderr_fd);
            let _ = libc::close(thread_stderr_fd);
        }
        return Err(io::Error::last_os_error()).context("failed to redirect stderr");
    }
    unsafe {
        let _ = libc::close(write_fd);
    }

    let join_handle = thread::spawn(move || {
        let mut reader = unsafe { File::from_raw_fd(read_fd) };
        let mut stderr_out = unsafe { File::from_raw_fd(thread_stderr_fd) };
        let mut log_out = log_file;
        let mut buf = [0u8; 8192];

        while let Ok(n) = reader.read(&mut buf) {
            if n == 0 {
                break;
            }
            let chunk = &buf[..n];
            let _ = stderr_out.write_all(chunk);
            let _ = stderr_out.flush();
            let _ = log_out.write_all(chunk);
            let _ = log_out.flush();
        }
    });

    Ok(StderrTeeGuard {
        saved_stderr_fd,
        join_handle: Some(join_handle),
    })
}
