#!/usr/bin/env python3
"""GeMoMa annotation wrapper, version 2.1.

Version 1 is the bash wrapper; this Python script replaces it. Comments that say "as in v1"
refer to the bash wrapper.

Annotates angiosperm genome sequences with GeMoMa and produces the final, renamed files
in one run, so no separate post-processing is needed:

    <out>/<Taxon>__<ACC>.genomic.fna.gz          genome sequence (compressed copy, or in place)
    <out>/<Taxon>__<ACC>__<vN>.genomic.gff.gz    annotation with exon features,
                                                 IDs <Taxon>__<Initials><number>
    <out>/<Taxon>__<ACC>__<vN>.cds.fasta         CDSs
    <out>/<Taxon>__<ACC>__<vN>.pep.fasta         proteins
    <out>/<Taxon>__<ACC>__<vN>.annotation.json   machine-readable record of the run
    <out>/README.md                              human-readable summary
    <out>/<ACC>_GeMoMa.zip                       archived GeMoMa working directory

Steps per genome sequence:
    0. provide the genome sequence as <Taxon>__<ACC>.genomic.fna.gz; if any sequence line is
       longer than --fasta-line-width (80), it is rewrapped with seqkit seq first, because
       BUSCO runs out of heap space on long unwrapped sequences
    1. optional: seqkit stats                         (--assembly-stats)
    2. GeMoMaPipeline with the references for its plant order
    3. protein BUSCO on the unfiltered predictions
    4. optimize_filter_v2.py with max_busco_loss 0.5, 1, 2, 5 until it returns thresholds
    5. GAF filtering with those thresholds
    6. AnnotationFinalizer, rename=SIMPLE, prefix <Taxon>__<Initials>
    7. gffread -F --keep-genes --force-exons adds exon features to the annotation
    8. CDS extraction (get_cds_from_assembly.py) and translation (transeq.py)
    9. protein BUSCO on the extracted proteins
   10. optional: genome BUSCO                          (--genome-busco)
   11. publish the files, write the JSON record and README
   12. archive gemoma_tmp: compress its GFF files with pigz, pack its BUSCO output into
       busco.tar.gz, then zip the whole directory as <ACC>_GeMoMa.zip

A failed run keeps gemoma_tmp unarchived and writes a JSON record with status "failed".
An accession whose JSON record says "success" is skipped, so batches can be resumed.

GeMoMa's own temporary directory, gemoma_tmp/GeMoMa_temp, is never kept: GeMoMa leaves it
behind when one of its commands fails, and it can fill the disk. It is deleted after a
success, after a failure, after an interruption, and from an earlier gemoma_tmp that a new
run moves aside.

Usage:
    gemoma_wrapper_v2.py --assembly FILE --order ORDER --annotation-version v1 [options]
    gemoma_wrapper_v2.py --mapping FILE --annotation-version v1 [options]

Mapping file: tab-separated, one genome sequence per line:
    path <TAB> order [<TAB> taxon <TAB> accession <TAB> version]
Empty optional fields are allowed; lines starting with # and a header starting with
"path" are ignored. A version in the mapping overrides --annotation-version.

File names following <Taxon>__<ACC>.genomic.fna[.gz] give taxon and accession; any
other name needs --taxon and --accession (or the mapping columns).

Exit status: 0 if every genome sequence succeeded or was skipped, 1 if any failed,
2 on usage or setup errors, 130 if the run was interrupted.

How the script is organised (top to bottom):
    Constants         naming patterns, fixed filter values, BUSCO loss levels
    General helpers   running tools with logging, checksums, gzip detection
    Input             reading --assembly or --mapping, and the reference mapping
    Run               one class per genome sequence, one method per step; execute() runs them
    README            the human-readable summary, built from the JSON record
    Main              command-line options, setup checks, tool versions and the batch loop

Each tool's output goes to a log: GeMoMa, BUSCO, the optimizer, gffread and seqkit to
gemoma_tmp/GeMoMa.log, the extraction tools to gemoma_tmp/get_pep_wd/get_pep.log (both archived
with the working directory; get_pep_wd itself is deleted after a successful run), and a one-line
summary per genome sequence to the run log.
"""
import argparse
import datetime
import glob
import gzip
import hashlib
import json
import os
import re
import shlex
import shutil
import signal
import socket
import subprocess
import sys

# ========================================================================================
# Constants
# ========================================================================================
# VERSION is written into every JSON record, so each annotation can be traced back to the
# wrapper version that produced it.
VERSION = "2.1"
# Accessions: GCA_/GCF_ (NCBI) or PBB_ (additional set), nine digits, a dot and a version,
# for example GCA_978657495.1.
ACCESSION_RE = r"(?:GC[AF]|PBB)_\d{9}\.\d+"
# Taxon names as used in file names: an optional "x_" for hybrids, then a capitalised genus
# and any number of "_"-separated parts (letters, digits, hyphens). Single underscores only,
# because "__" separates taxon, accession and annotation version.
TAXON_RE = r"(?:x_)?[A-Z][A-Za-z0-9-]*(?:_[A-Za-z0-9-]+)*"
# The naming convention for input genome sequences: <Taxon>__<ACC>.genomic.fna[.gz]
# (.fa and .fasta are accepted too). Files named this way need no --taxon or --accession.
CONVENTION_RE = re.compile(rf"(?P<taxon>{TAXON_RE})__(?P<accession>{ACCESSION_RE})"
                           r"\.genomic\.(?:fna|fa|fasta)(?:\.gz)?")
# The optimizer is tried with these maximum BUSCO losses (in percent), in this order, until
# it returns thresholds. If it fails at 5, the genome sequence is marked as failed.
BUSCO_LOSS_LEVELS = (0.5, 1, 2, 5)
# GAF filter terms that are the same for every genome sequence: complete models only (start
# with M, end with a stop), at least 20 amino acids and a GeMoMa score of at least 100.
FIXED_FILTER = {"start": "M", "stop": "*", "aa": 20, "score": 100}
# Alternative transcripts are kept if supported by at least this percentage of the
# references (GAF atf=sumWeight>=Y, with Y rounded down).
SUMWEIGHT_PERCENT = 30
# The open run log; set in main() and used by log(). None during a dry run.
LOG_HANDLE = None


# ----------------------------------------------------------------------------------------
# General helpers
# ----------------------------------------------------------------------------------------

# Raised by any step that fails. The message becomes the "message" field of the JSON record,
# and the run moves on to the next genome sequence.
class StepError(Exception):
    """A step failed; the message explains why."""


# Current time with time zone, e.g. 2026-11-10T18:37:02+01:00, for the JSON record and logs.
def now():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


# Print a timestamped line to the terminal and, outside a dry run, to the run log.
def log(message):
    line = f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S} {message}"
    print(line, flush=True)
    if LOG_HANDLE:
        LOG_HANDLE.write(line + "\n")
        LOG_HANDLE.flush()


# Turn a command list into a copy-and-paste shell line. Used for the logs, the JSON record and
# the README, so every tool call can be repeated by hand.
def quote(command):
    return " ".join(shlex.quote(str(part)) for part in command)


# Run one external tool. Its command line, all output and its exit code go into log_path, so a
# failure can be traced afterwards. With capture=True, standard output is also returned
# (needed for the optimizer's thresholds and seqkit's table); errors still go to the log.
def run(command, log_path, cwd=None, capture=False):
    """Run a command, appending its output to log_path. Returns (exit code, stdout text)."""
    with open(log_path, "a", encoding="utf-8") as handle:
        handle.write(f"\n### {now()}\n$ {quote(command)}\n")
        handle.flush()
        if capture:
            proc = subprocess.run([str(c) for c in command], cwd=cwd, stdin=subprocess.DEVNULL,
                                  stdout=subprocess.PIPE, stderr=handle, universal_newlines=True)
            handle.write(proc.stdout)
        else:
            proc = subprocess.run([str(c) for c in command], cwd=cwd, stdin=subprocess.DEVNULL,
                                  stdout=handle, stderr=subprocess.STDOUT)
        handle.write(f"### exit code: {proc.returncode}\n")
    return proc.returncode, (proc.stdout if capture else "")


# SHA-256 checksum of a file, read in 1 MB blocks so large genome sequences fit in memory.
def sha256(path, chunk=1 << 20):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


# Detect gzip by its first two bytes (1f 8b) instead of trusting the file extension.
def is_gzipped(path):
    with open(path, "rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


# File wrapper that feeds every byte read into a SHA-256 digest, so the checksum of a gzipped
# file is computed in the same pass that decompresses it.
class HashingReader:
    def __init__(self, handle):
        self.handle, self.digest = handle, hashlib.sha256()

    def read(self, size=-1):
        data = self.handle.read(size)
        self.digest.update(data)
        return data


# Read a FASTA file (gzipped or not) once and return:
#   fasta            whether the first non-blank character is ">"
#   sha256           checksum of the file as it is on disk
#   sequence_sha256  checksum of the content without line breaks: header lines (trailing
#                    whitespace removed) and the sequences with all whitespace removed. Two files
#                    that differ only in line width, line endings or compression have the same value.
#   longest_line     length of the longest sequence line; header lines don't count
# Works on 1 MB blocks without collecting lines, so a sequence of hundreds of Mb on a single
# line needs no more memory than a short one.
def scan_fasta(path, chunk=1 << 20):
    sequences = hashlib.sha256()
    longest = current = 0
    line_start, in_header, header, first = True, False, b"", None
    with open(path, "rb") as raw:
        hashing = HashingReader(raw)
        reader = gzip.GzipFile(fileobj=hashing, mode="rb") if is_gzipped(path) else hashing
        while True:
            block = reader.read(chunk)
            if not block:
                break
            if first is None and block.strip():
                first = block.lstrip()[:1]
            block = block.replace(b"\r", b"")
            pos, size = 0, len(block)
            while pos < size:
                if line_start:
                    in_header = block.startswith(b">", pos)
                if in_header:
                    end = block.find(b"\n", pos)
                    if end == -1:
                        header += block[pos:]
                        pos, line_start = size, False
                    else:
                        sequences.update((header + block[pos:end]).rstrip() + b"\n")
                        header, pos, line_start = b"", end + 1, True
                else:
                    # Everything up to the next header line is sequence.
                    end = block.find(b"\n>", pos)
                    end = size if end == -1 else end + 1
                    region = block[pos:end]
                    sequences.update(region.translate(None, b" \t\n"))
                    parts = region.split(b"\n")
                    current += len(parts[0])
                    if len(parts) > 1:
                        longest = max(longest, current)
                        if len(parts) > 2:
                            longest = max(longest, max(map(len, parts[1:-1])))
                        current = len(parts[-1])
                    line_start = region.endswith(b"\n")
                    pos = end
        # Read whatever the decompressor left, so the checksum covers the whole file.
        while hashing.read(chunk):
            pass
    return {"fasta": first == b">", "sha256": hashing.digest.hexdigest(),
            "sequence_sha256": sequences.hexdigest(), "longest_line": max(longest, current)}


# Number of records in a FASTA file (lines starting with ">").
def count_fasta(path):
    with open(path, "rb") as handle:
        return sum(1 for line in handle if line.startswith(b">"))


# True if path lies inside root after resolving symlinks. BUSCO runs in Docker and only sees
# the mounted directory, so every file it reads or writes must be inside that mount.
def inside(path, root):
    path, root = os.path.realpath(path), os.path.realpath(root)
    return path == root or path.startswith(root + os.sep)


# First line of a tool's output, used for version strings ("not available" if the tool is
# missing or fails). With contains, the first line holding that text is preferred (zip prints
# a copyright line before its version). Times out after 5 minutes so a hanging tool can't
# block the run.
def tool_output(command, contains=None):
    try:
        proc = subprocess.run(command, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, universal_newlines=True, timeout=300)
        lines = [line.strip() for line in proc.stdout.splitlines() if line.strip()]
        if contains:
            lines = [line for line in lines if contains in line] or lines
        return lines[0] if lines else "not available"
    except (OSError, subprocess.SubprocessError):
        return "not available"


# Number of features per type (column 3) in an uncompressed GFF, e.g. {"gene": 31250, ...}.
# Used to compare the annotation before and after gffread.
def count_features(path):
    counts = {}
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) >= 9:
                counts[cols[2]] = counts.get(cols[2], 0) + 1
    return counts


# ----------------------------------------------------------------------------------------
# Input
# ----------------------------------------------------------------------------------------

# Accept "v1" or "1" and always return "v1". Returns None for an empty value, so the batch-wide
# --annotation-version can fill in; raises ValueError for anything else.
def normalize_version(value):
    if value is None or not str(value).strip():
        return None
    value = str(value).strip()
    if not re.fullmatch(r"v?\d+", value):
        raise ValueError(f"annotation version must look like v1 or 1, got {value!r}")
    return value if value.startswith("v") else f"v{value}"


def build_entry(path, order, taxon, accession, version, default_version, source):
    """Validate one genome sequence and return its settings, or raise ValueError."""
    if not path:
        raise ValueError(f"{source}: missing path")
    if not order:
        raise ValueError(f"{source}: missing order")
    path = os.path.abspath(path)
    # A conventional file name supplies taxon and accession. If they were also given explicitly,
    # they must agree with the name, otherwise the input is ambiguous.
    match = CONVENTION_RE.fullmatch(os.path.basename(path))
    if match:
        if taxon and taxon != match.group("taxon"):
            raise ValueError(f"{source}: taxon {taxon} differs from file name ({match.group('taxon')})")
        if accession and accession != match.group("accession"):
            raise ValueError(f"{source}: accession {accession} differs from file name "
                             f"({match.group('accession')})")
        taxon, accession = match.group("taxon"), match.group("accession")
    elif not taxon or not accession:
        raise ValueError(f"{source}: {os.path.basename(path)} doesn't follow "
                         "<Taxon>__<ACC>.genomic.fna[.gz]; taxon and accession are required")
    if not re.fullmatch(TAXON_RE, taxon):
        raise ValueError(f"{source}: invalid taxon {taxon!r}")
    if not re.fullmatch(ACCESSION_RE, accession):
        raise ValueError(f"{source}: invalid accession {accession!r}")
    # The version from the mapping (if any) overrides the batch-wide --annotation-version.
    version = normalize_version(version) or default_version
    if not version:
        raise ValueError(f"{source}: annotation version is required (--annotation-version)")
    return {"path": path, "order": order.strip(), "taxon": taxon, "accession": accession,
            "version": version, "source": source}


# Collect all genome sequences to process, from --assembly (one) or --mapping (many).
# Returns the valid entries and a list of error messages; main() stops if there are errors,
# so a typo in one mapping line is caught before any annotation starts.
def read_inputs(args):
    default_version = normalize_version(args.annotation_version)
    entries, errors = [], []
    if args.assembly:
        try:
            entries.append(build_entry(args.assembly, args.order, args.taxon, args.accession,
                                       None, default_version, "--assembly"))
        except ValueError as error:
            errors.append(str(error))
        return entries, errors
    first = True
    with open(args.mapping, encoding="utf-8") as handle:
        for number, line in enumerate(handle, start=1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            # Pad with empty fields so short lines (path and order only) work.
            fields = [field.strip() for field in line.split("\t")] + [""] * 5
            # A header is the first line that isn't empty or a comment, starting with "path".
            header = first and fields[0].lower() == "path"
            first = False
            if header:
                continue
            try:
                entries.append(build_entry(fields[0], fields[1], fields[2] or None, fields[3] or None,
                                           fields[4] or None, default_version,
                                           f"{args.mapping}:{number}"))
            except ValueError as error:
                errors.append(str(error))
    return entries, errors


# Read references_mapping.tsv (order<TAB>basename) into {order: [reference paths]}.
# Each basename must have <basename>.fna.gz and <basename>.gff.gz in the reference directory;
# a basename that already ends in .fna.gz or .gff.gz is accepted too. The order of lines in
# the file sets the order of the references, and so their IDs R0, R1, ...
def read_references(mapping_path, reference_dir):
    """Return {order: [basename paths]} in file order."""
    references = {}
    with open(mapping_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2 or not fields[0].strip() or not fields[1].strip():
                continue
            if fields[0].strip().lower() == "order":
                continue
            base = fields[1].strip()
            for suffix in (".fna.gz", ".gff.gz"):
                if base.endswith(suffix):
                    base = base[:-len(suffix)]
            path = base if os.path.isabs(base) else os.path.join(reference_dir, base)
            references.setdefault(fields[0].strip(), []).append(os.path.abspath(path))
    return references


# ----------------------------------------------------------------------------------------
# One genome sequence
# ----------------------------------------------------------------------------------------

# Everything for one genome sequence: paths, the JSON record and one method per step.
# execute() runs the steps in order; any StepError stops this genome sequence only.
class Run:
    def __init__(self, entry, args, references, tools):
        self.entry, self.args, self.tools = entry, args, tools
        self.taxon, self.accession, self.version = entry["taxon"], entry["accession"], entry["version"]
        self.order = entry["order"]
        self.references = references.get(self.order, [])
        # Output goes next to the input genome sequence by default, or into
        # <alternative_output_dir>/<ACCESSION> so several runs can share one output root.
        if args.alternative_output_dir:
            self.out = os.path.join(os.path.abspath(args.alternative_output_dir), self.accession)
        else:
            self.out = os.path.dirname(entry["path"])
        # Base name for all annotation files, e.g. Digitalis_purpurea__GCA_978657495.1__v1.
        self.stem = f"{self.taxon}__{self.accession}__{self.version}"
        # gemoma_tmp holds all intermediate files. Final files are prepared in gemoma_tmp/final
        # ("staging") and only moved into the output directory once every step has succeeded.
        self.tmp = os.path.join(self.out, "gemoma_tmp")
        self.busco_dir = os.path.join(self.tmp, "busco")
        self.stage = os.path.join(self.tmp, "final")
        self.gemoma_log = os.path.join(self.tmp, "GeMoMa.log")
        self.json_path = os.path.join(self.out, f"{self.stem}.annotation.json")
        self.readme_path = os.path.join(self.out, "README.md")
        self.genome_name = f"{self.taxon}__{self.accession}.genomic.fna.gz"
        self.final_names = {
            "annotation": f"{self.stem}.genomic.gff.gz",
            "cds": f"{self.stem}.cds.fasta",
            "proteins": f"{self.stem}.pep.fasta",
        }
        # Gene ID prefix for AnnotationFinalizer: <Taxon>__<Initials>, where the initials are the
        # first letters of the first two name parts, as in v1 (Digitalis_purpurea -> DP; the hybrid
        # x_Bolboschoenoplectus_mariqueter -> XB). GeMoMa appends the gene number and the
        # transcript suffix, giving IDs such as Digitalis_purpurea__DP00010.1.
        genus, _, rest = self.taxon.partition("_")
        self.initials = (genus[:1] + rest[:1]).upper()
        self.prefix = f"{self.taxon}__{self.initials}"
        # GAF's atf threshold: 30% of the number of references, rounded down (e.g. 10 -> 3).
        self.sumweight = len(self.references) * SUMWEIGHT_PERCENT // 100
        # The machine-readable record of this run, written as <stem>.annotation.json. It starts
        # with status "running" and is filled in step by step; the README is generated from it.
        self.record = {
            "schema": "gemoma_wrapper_run/1",
            "wrapper_version": VERSION,
            "status": "running",
            "failed_step": None,
            "message": None,
            "accession": self.accession,
            "taxon": self.taxon,
            "order": self.order,
            "annotation_version": self.version,
            "host": socket.gethostname(),
            "started": now(),
            "finished": None,
            "input": {"path": entry["path"], "source": entry["source"]},
            "output_dir": self.out,
            "references": [{"id": f"R{i}", "basename": os.path.basename(ref),
                            "genome_sequence": f"{ref}.fna.gz", "annotation": f"{ref}.gff.gz"}
                           for i, ref in enumerate(self.references)],
            "settings": {"threads": args.threads, "min_heap": args.min_heap, "max_heap": args.max_heap,
                         "min_free_gb": args.min_free_gb},
            "assembly_stats": None,
            "fixed_filter": dict(FIXED_FILTER),
            "sumWeight": {"percent_of_references": SUMWEIGHT_PERCENT, "value": self.sumweight},
            "optimizer": {"grid": grid(args), "attempts": [], "final_max_busco_loss": None},
            "thresholds": None,
            "gene_id_prefix": self.prefix,
            "counts": {},
            "busco": {"image": args.busco_image, "lineage": args.busco_lineage,
                      "prefilter_protein": None, "protein": None, "genome": None},
            "files": [],
            "archive": None,
            "tools": tools,
            "commands": {},
            "warnings": [],
        }

    # ---------------- checks before running ----------------

    # Resume support: a genome sequence whose JSON record says "success" is skipped.
    def finished_before(self):
        if not os.path.isfile(self.json_path):
            return False
        try:
            with open(self.json_path, encoding="utf-8") as handle:
                return json.load(handle).get("status") == "success"
        except (OSError, ValueError):
            return False

    # Checks that need no changes on disk: input present, references for the order exist, no
    # final outputs from an earlier run would be overwritten, and Docker can see the paths.
    # Problems here skip the genome sequence before anything is created.
    def preflight(self):
        """Problems that stop this genome sequence before anything is changed."""
        problems = []
        if not os.path.isfile(self.entry["path"]) or os.path.getsize(self.entry["path"]) == 0:
            problems.append(f"genome sequence missing or empty: {self.entry['path']}")
        if not self.references:
            problems.append(f"no references for order {self.order!r}")
        for ref in self.references:
            for suffix in (".fna.gz", ".gff.gz"):
                if not os.path.isfile(ref + suffix) or os.path.getsize(ref + suffix) == 0:
                    problems.append(f"reference missing or empty: {ref}{suffix}")
        # README.md is included: one that exists here wasn't written by this run (a successful
        # run is skipped before this check), so it must not be replaced.
        for name in list(self.final_names.values()) + [f"{self.accession}_GeMoMa",
                                                       f"{self.accession}_GeMoMa.zip", "README.md"]:
            if os.path.lexists(os.path.join(self.out, name)):
                problems.append(f"output already exists: {os.path.join(self.out, name)}")
        mount = self.args.docker_mount
        checks = [("output directory", self.out), ("BUSCO lineage", self.args.busco_lineage)]
        # With --in-place the genome sequence stays in its own directory, which genome BUSCO
        # must be able to see as well.
        if self.args.genome_busco and self.args.in_place:
            checks.append(("genome sequence (needed for --genome-busco)",
                           os.path.dirname(self.entry["path"])))
        for label, path in checks:
            if not inside(path, mount):
                problems.append(f"{label} is outside the Docker mount {mount}: {path}")
        # Optional (--min-free-gb): refuse to start when the disk is nearly full, instead of
        # failing hours later. Measured where the output directory is, or will be, created.
        if self.args.min_free_gb > 0:
            probe = self.out
            while not os.path.exists(probe) and os.path.dirname(probe) != probe:
                probe = os.path.dirname(probe)
            free = shutil.disk_usage(probe).free / 1024 ** 3
            if free < self.args.min_free_gb:
                problems.append(f"only {free:.0f} GB free in {probe}, less than "
                                f"--min-free-gb {self.args.min_free_gb:g}")
        return problems

    # ---------------- steps ----------------

    # Shorthand to stop the current step with a readable message.
    def fail(self, step, message):
        raise StepError(f"{step}: {message}")

    # Step 0: provide the genome sequence as <Taxon>__<ACC>.genomic.fna.gz, compressed and with no
    # sequence line longer than --fasta-line-width. BUSCO runs out of heap space on long
    # sequences written on a single line, so such files are rewrapped with seqkit seq -w.
    #   default:    a copy in the output directory; the original stays untouched
    #   --in-place: the original itself is renamed (and compressed and rewrapped if needed)
    # The input is read once first, for its checksum, its longest sequence line and a checksum
    # of its sequences that ignores line breaks. Then:
    #   - a conventional, gzipped, wrapped file in the right place is used as it is
    #   - an existing file with the target name is reused only if it holds the same sequences;
    #     if it isn't compressed or wrapped, it is replaced by a file with the same sequences
    #   - anything else is written under a temporary name, tested with gzip -t and, if it was
    #     newly compressed or rewrapped, read again to confirm it holds exactly the sequences of
    #     the input. Only then does it get the target name.
    # The input file is changed only with --in-place. Without it, an input that already has the
    # target name but isn't compressed or wrapped can't be prepared (there is no other place for
    # the new file), so the genome sequence fails with a message naming the two ways out:
    # --in-place, or --alternative_output_dir for a copy elsewhere. Likewise, an existing file
    # with the target name is never replaced without --in-place.
    def prepare_genome(self, dry_run):
        """Return the compressed, wrapped, conventionally named genome sequence used for the run."""
        source = self.entry["path"]
        width = self.args.fasta_line_width
        gz = is_gzipped(source)
        info = self.record["input"]
        info.update(was_gzipped=gz, line_width=width)
        if self.args.in_place:
            target = os.path.join(os.path.dirname(source), self.genome_name)
        else:
            target = os.path.join(self.out, self.genome_name)
        info["mode"] = "in_place" if self.args.in_place else "copy"
        info["genome_sequence"] = target
        same = os.path.realpath(source) == os.path.realpath(target)
        # Dry run: only describe what would happen, without reading the file.
        if dry_run:
            if same and gz:
                fallback = ("otherwise rewrap it in place with seqkit" if self.args.in_place else
                            "otherwise FAIL, because the input is only changed with --in-place")
                return target, (f"use as is if no sequence line is longer than {width} characters, "
                                f"{fallback}: {target}")
            if self.args.in_place:
                action = "compress with pigz" if not gz else "rename"
            else:
                action = "compress a copy with pigz" if not gz else "copy"
            return target, (f"{action} -> {target} (rewrapped with seqkit instead if any sequence "
                            f"line is longer than {width} characters)")
        scan = scan_fasta(source)
        if not scan["fasta"]:
            self.fail("genome", f"not a FASTA file: {source}")
        wrapped = scan["longest_line"] <= width
        info.update(sha256=scan["sha256"], longest_line=scan["longest_line"], rewrapped=not wrapped)
        if same and gz and wrapped:
            return target, "use as is"
        if same and not self.args.in_place:
            need = " and ".join(n for n, ok in (("compressed", gz), (f"rewrapped to {width} "
                                f"characters (longest line {scan['longest_line']:,})", wrapped)) if not ok)
            self.fail("genome", f"the input needs to be {need}, but it already has the final name "
                                f"and is only changed with --in-place; use --in-place, or "
                                f"--alternative_output_dir to write a prepared copy elsewhere. "
                                f"The input is unchanged")
        # A file with the target name (from an earlier run) is reused only if it holds the same
        # sequences, and kept only if it is also compressed and wrapped.
        if os.path.lexists(target) and not same:
            existing = scan_fasta(target)
            if existing["sequence_sha256"] != scan["sequence_sha256"]:
                self.fail("genome", f"{target} exists with different sequences")
            if is_gzipped(target) and existing["longest_line"] <= width:
                info["rewrapped"] = False
                return target, "existing copy has identical sequences"
            if not self.args.in_place:
                self.fail("genome", f"{target} exists with the same sequences but isn't compressed "
                                    f"or wrapped; it is only replaced with --in-place. Move it away "
                                    f"and run again")
        os.makedirs(os.path.dirname(target), exist_ok=True)
        partial = os.path.join(os.path.dirname(target), f".{self.genome_name}.partial.{os.getpid()}.gz")
        try:
            if not wrapped:
                # seqkit writes gzip itself because the output name ends in .gz.
                command = [self.args.seqkit, "seq", "-w", width, "-j", self.args.threads,
                           "-o", partial, source]
                self.record["commands"]["seqkit_wrap"] = quote(command)
                code, _ = run(command, self.gemoma_log)
                if code != 0:
                    self.fail("genome", f"seqkit seq failed (exit code {code}), see GeMoMa.log")
                action = f"rewrapped with seqkit (longest line {scan['longest_line']:,} -> {width})"
            elif gz:
                if self.args.in_place:
                    # Already compressed and wrapped: renaming is enough.
                    os.replace(source, target)
                    return target, "renamed in place"
                shutil.copy2(source, partial)
                action = "copied"
            else:
                with open(partial, "wb") as out:
                    code = subprocess.run([self.args.pigz, "-c", "-p", str(self.args.threads), source],
                                          stdout=out).returncode
                if code != 0:
                    self.fail("genome", "pigz failed")
                action = "compressed"
            # Check the new file before it replaces anything.
            if subprocess.run(["gzip", "-t", partial]).returncode != 0:
                self.fail("genome", "new genome sequence file failed gzip -t")
            if action != "copied":
                check = scan_fasta(partial)
                if check["sequence_sha256"] != scan["sequence_sha256"]:
                    self.fail("genome", "the new genome sequence file doesn't hold the same sequences "
                                        "as the input; the input is unchanged")
                if check["longest_line"] > width:
                    self.fail("genome", f"the new genome sequence file still has lines of "
                                        f"{check['longest_line']:,} characters")
            os.replace(partial, target)
            # In place: the original is removed only after its replacement has passed the checks.
            if self.args.in_place and not same and os.path.lexists(source):
                os.remove(source)
        finally:
            if os.path.exists(partial):
                os.remove(partial)
        return target, action

    # Optional (--assembly-stats): seqkit stats on the genome sequence. Columns are found by
    # name, so the order of seqkit's columns doesn't matter. A failure here only adds a
    # warning, because the statistics aren't needed for the annotation itself.
    def assembly_stats(self, genome):
        command = [self.args.seqkit, "stats", "-a", "-T", "-N", "90", "-j", "1", genome]
        self.record["commands"]["seqkit_stats"] = quote(command)
        code, text = run(command, self.gemoma_log, capture=True)
        lines = [line for line in text.splitlines() if line.strip()]
        if code != 0 or len(lines) < 2:
            self.record["warnings"].append("seqkit stats failed; see GeMoMa.log")
            return
        header, values = lines[0].split("\t"), lines[1].split("\t")
        row = dict(zip(header, values))
        # seqkit column -> key in the JSON record. N50_num is the L50 (number of sequences that
        # make up half the total length).
        wanted = {"num_seqs": "number_of_sequences", "sum_len": "total_length", "N50": "N50",
                  "N50_num": "L50", "max_len": "longest_sequence", "GC(%)": "GC_percent",
                  "sum_n": "N_bases"}
        stats = {}
        for column, key in wanted.items():
            if column in row:
                try:
                    number = float(row[column].replace(",", ""))
                    stats[key] = int(number) if number.is_integer() else number
                except ValueError:
                    stats[key] = row[column]
        self.record["assembly_stats"] = stats

    # Build a GeMoMa command: java with the heap settings, the JAR and the GeMoMa tool name.
    def java(self, tool, parameters):
        return (["java", f"-Xms{self.args.min_heap}", f"-Xmx{self.args.max_heap}", "-jar",
                 self.args.gemoma_jar, "CLI", tool] + parameters)

    # Step 1: GeMoMaPipeline, called as in v1. Each reference is passed as s=own with its own
    # ID (R0, R1, ...), annotation (a=) and genome sequence (g=). The pipeline's own GAF only
    # keeps complete models; its AnnotationFinalizer is switched off (r=NO), because renaming
    # happens later. Runs inside gemoma_tmp so GeMoMa's GeMoMa_temp ends up there too.
    # Afterwards, the outputs needed later must exist and be non-empty.
    def gemoma_pipeline(self, genome):
        parameters = [f"t={genome}"]
        for i, ref in enumerate(self.references):
            parameters += ["s=own", f"i=R{i}", f"a={ref}.gff.gz", f"g={ref}.fna.gz"]
        parameters += [f"outdir={self.tmp}", "o=true", "p=true", "Extractor.r=true",
                       f"threads={self.args.threads}",
                       f"GeMoMa.ru=true",
                       f"GAF.f=start=='{FIXED_FILTER['start']}' and stop=='{FIXED_FILTER['stop']}' "
                       f"and aa>={FIXED_FILTER['aa']}",
                       "AnnotationFinalizer.r=NO"]
        command = self.java("GeMoMaPipeline", parameters)
        self.record["commands"]["gemoma_pipeline"] = quote(command)
        code, _ = run(command, self.gemoma_log, cwd=self.tmp)
        if code != 0:
            self.fail("GeMoMaPipeline", f"exit code {code}, see GeMoMa.log")
        # Files used by later steps: proteins for BUSCO, the GFF with GeMoMa's scores for the
        # optimizer, and one unfiltered prediction file per reference for GAF.
        needed = ["predicted_proteins.fasta", "final_annotation.gff"] + \
                 [f"unfiltered_predictions_from_species_{i}.gff" for i in range(len(self.references))]
        missing = [name for name in needed
                   if not os.path.isfile(os.path.join(self.tmp, name))
                   or os.path.getsize(os.path.join(self.tmp, name)) == 0]
        if missing:
            self.fail("GeMoMaPipeline", f"missing or empty output: {', '.join(missing)}")

    # Run BUSCO in Docker, as in v1, and store its summary line (C:...%[S:...],F:...,M:...,n:...)
    # in record["busco"][key]. Used three times:
    #   prefilter_protein: unfiltered predicted proteins, input for the optimizer
    #   protein:           the final, extracted proteins
    #   genome:            the genome sequence (optional, --genome-busco)
    # Returns the path of BUSCO's full_table.tsv, which the optimizer needs.
    def busco(self, key, input_path, name, mode):
        # sudo -n never asks for a password: it fails at once instead of waiting at a prompt
        # nobody sees, hours into the run.
        command = ["sudo", "-n", "docker", "run", "--rm", "-v",
                   f"{self.args.docker_mount}:{self.args.docker_mount}",
                   self.args.busco_image, "busco", "-i", input_path, "-l", self.args.busco_lineage,
                   "-c", self.args.threads, "--out_path", self.busco_dir, "-o", name, "-m", mode,
                   "--offline", "--opt-out-run-stats", "-f"]
        self.record["commands"][f"busco_{key}"] = quote(command)
        # The container sees only the mounted directory.
        if not inside(input_path, self.args.docker_mount):
            self.fail(f"BUSCO {key}", f"input is outside the Docker mount: {input_path}")
        code, _ = run(command, self.gemoma_log)
        if code != 0:
            self.fail(f"BUSCO {key}", f"exit code {code}, see GeMoMa.log")
        run_dir = os.path.join(self.busco_dir, name)
        # BUSCO writes short_summary*.txt; its results line is the one starting with C:..%[S:
        summaries = sorted(glob.glob(os.path.join(glob.escape(run_dir), "**", "short_summary*.txt"),
                                     recursive=True))
        line = None
        for summary in summaries:
            with open(summary, encoding="utf-8", errors="replace") as handle:
                for text in handle:
                    if re.search(r"C:[0-9.]+%\[S:", text):
                        line = text.strip()
                        break
            if line:
                break
        if not line:
            self.fail(f"BUSCO {key}", "no summary line found")
        self.record["busco"][key] = line
        tables = sorted(glob.glob(os.path.join(glob.escape(run_dir), "**", "full_table.tsv"),
                                  recursive=True))
        return tables[0] if tables else None

    # Step 2: optimize_filter_v2.py with max_busco_loss 0.5, 1, 2 and 5, stopping at the first
    # level that returns thresholds. Success means exit code 0 and a last output line of four
    # numbers (score/aa iAA pAA lpm); anything else, including "null", counts as a failure.
    # The full search grid is passed explicitly, so the JSON record states what was searched.
    # Every attempt is recorded, and each level writes its own filter log.
    def optimize(self, full_table):
        g = self.record["optimizer"]["grid"]
        for level in BUSCO_LOSS_LEVELS:
            filter_log = os.path.join(self.tmp, f"filter_max_busco_loss_{level:g}.log")
            command = [self.args.python, self.args.optimizer,
                       "--gff", os.path.join(self.tmp, "final_annotation.gff"),
                       "--busco", full_table, "--log", filter_log, "--max_busco_loss", level]
            # :g writes 100 and 0.05 rather than 100.0, so the values are valid whether the
            # optimizer reads them as integers or as decimals.
            for name in ("spa", "iaa", "paa", "lpm"):
                for part in ("start", "stop", "step"):
                    command += [f"--{name}_{part}", f"{g[name][part]:g}"]
            code, text = run(command, self.gemoma_log, capture=True)
            # The optimizer prints the four thresholds on its last line (or null if none fit).
            numbers = text.strip().splitlines()[-1].split() if text.strip() else []
            attempt = {"max_busco_loss": level, "exit_code": code, "output": text.strip()[-200:],
                       "log": os.path.basename(filter_log), "result": "failed", "thresholds": None}
            try:
                if code == 0 and len(numbers) == 4:
                    values = [float(n) for n in numbers]
                    attempt["result"] = "ok"
                    attempt["thresholds"] = dict(zip(("score/aa", "iAA", "pAA", "lpm"), values))
            except ValueError:
                pass
            self.record["optimizer"]["attempts"].append(attempt)
            self.record["commands"].setdefault("optimizer", []).append(quote(command))
            if attempt["result"] == "ok":
                self.record["optimizer"]["final_max_busco_loss"] = level
                self.record["thresholds"] = attempt["thresholds"]
                return attempt["thresholds"]
            log(f"  {self.accession}: optimizer found no thresholds at max_busco_loss {level:g}")
        # The exit codes help to tell a search without a result from a crash of the optimizer,
        # for example over an option it doesn't know.
        codes = ", ".join(str(a["exit_code"]) for a in self.record["optimizer"]["attempts"])
        self.fail("optimizer", f"no thresholds found at max_busco_loss 0.5, 1, 2 or 5 "
                               f"(exit codes {codes}; see GeMoMa.log)")

    # Step 3: GAF filtering with the optimized thresholds, using the same expression as v1
    # (note iAA and pAA use ">", the other thresholds ">="). Takes the unfiltered predictions
    # from all references and keeps alternative transcripts with sumWeight >= Y.
    def gaf(self, t):
        f = FIXED_FILTER
        # The filter expression; :g writes 0.4 rather than 0.4000000001 and 5 rather than 5.0.
        expression = (f"start=='{f['start']}' and stop=='{f['stop']}' and aa>={f['aa']} "
                      f"and score/aa>='{t['score/aa']:g}' and iAA>{t['iAA']:g} and pAA>{t['pAA']:g} "
                      f"and score>={f['score']} and lpm>={t['lpm']:g}")
        parameters = [f"g={os.path.join(self.tmp, f'unfiltered_predictions_from_species_{i}.gff')}"
                      for i in range(len(self.references))]
        parameters += [f"f={expression}", f"atf=sumWeight>={self.sumweight}",
                       f"outdir={os.path.join(self.tmp, 'filtered')}{os.sep}"]
        command = self.java("GAF", parameters)
        self.record["commands"]["gaf"] = quote(command)
        self.record["gaf_filter"] = expression
        code, _ = run(command, self.gemoma_log, cwd=self.tmp)
        result = os.path.join(self.tmp, "filtered", "filtered_predictions.gff")
        if code != 0 or not os.path.isfile(result) or os.path.getsize(result) == 0:
            self.fail("GAF", f"exit code {code} or empty filtered_predictions.gff, see GeMoMa.log")
        return result

    # Step 4: AnnotationFinalizer renames genes with the prefix <Taxon>__<Initials> (rename=SIMPLE)
    # and writes finalized/final_annotation.gff, which is returned uncompressed for the next step.
    def finalize(self, genome, filtered):
        outdir = os.path.join(self.tmp, "finalized")
        os.makedirs(outdir, exist_ok=True)
        command = self.java("AnnotationFinalizer", [f"g={genome}", f"a={filtered}", "tf=true",
                                                    "rename=SIMPLE", f"p={self.prefix}",
                                                    f"outdir={outdir}{os.sep}", "n=false"])
        self.record["commands"]["annotation_finalizer"] = quote(command)
        code, _ = run(command, self.gemoma_log, cwd=self.tmp)
        result = os.path.join(outdir, "final_annotation.gff")
        if code != 0 or not os.path.isfile(result) or os.path.getsize(result) == 0:
            self.fail("AnnotationFinalizer", f"exit code {code} or empty final_annotation.gff")
        return result

    # Step 5: add exon features with gffread. GeMoMa writes gene, mRNA and CDS features only;
    # -F keeps all attributes, --keep-genes keeps the gene features and --force-exons writes an
    # exon feature for every CDS segment. gffread replaces the comment lines at the top of the
    # GFF with its own and may change the order of alternative transcripts; the features
    # themselves must all survive, which is checked here: the numbers of gene, mRNA and CDS
    # features must be the same before and after, and exon features must be present.
    # The result is counted, then compressed into the staging directory under its final name.
    # mtime=0 makes the gzip output identical for identical content, so checksums are
    # reproducible.
    def add_exons(self, annotation):
        outdir = os.path.join(self.tmp, "exons")
        os.makedirs(outdir, exist_ok=True)
        result = os.path.join(outdir, "final_annotation.gff")
        # gffread writes its command line into the header of the GFF. It is called from gemoma_tmp
        # with paths relative to it, so that line doesn't contain the output directory and the
        # published GFF is identical, checksum included, wherever the run took place.
        command = [self.args.gffread, os.path.relpath(annotation, self.tmp), "-F", "--keep-genes",
                   "--force-exons", "-o", os.path.relpath(result, self.tmp)]
        self.record["commands"]["gffread_add_exons"] = quote(command)
        code, _ = run(command, self.gemoma_log, cwd=self.tmp)
        if code != 0 or not os.path.isfile(result) or os.path.getsize(result) == 0:
            self.fail("gffread", f"exit code {code} or empty output, see GeMoMa.log")
        with open(result, encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if not line.startswith("#"):
                    break
                if os.path.realpath(self.out) in line or self.out in line:
                    self.record["warnings"].append("the GFF header contains the output directory "
                                                   "(given --gffread as a full path?)")
                    break
        before, after = count_features(annotation), count_features(result)
        changed = [f"{kind} {before.get(kind, 0)} -> {after.get(kind, 0)}"
                   for kind in ("gene", "mRNA", "CDS") if before.get(kind, 0) != after.get(kind, 0)]
        if changed:
            self.fail("gffread", f"feature counts changed ({', '.join(changed)}); "
                                 f"compare finalized/ and exons/ in gemoma_tmp")
        if not after.get("exon"):
            self.fail("gffread", "no exon features in the output")
        self.record["counts"].update(genes=after.get("gene", 0), transcripts=after.get("mRNA", 0),
                                     exons=after["exon"])
        os.makedirs(self.stage, exist_ok=True)
        staged = os.path.join(self.stage, self.final_names["annotation"])
        with open(result, "rb") as source, gzip.GzipFile(staged, "wb", mtime=0) as target:
            shutil.copyfileobj(source, target)
        return staged

    # Step 6: CDS extraction with get_cds_from_assembly.py and translation with transeq.py,
    # replacing GeMoMa's Extractor. Works in gemoma_tmp/get_pep_wd; the tools' output goes to
    # get_pep.log. The CDS and protein files are found by name and moved to the staging
    # directory under their final names. The record notes the counts, and a warning if they
    # differ. The tool's version is read from its log line ("... version 0.3.").
    def extract(self, genome, annotation):
        work = os.path.join(self.tmp, "get_pep_wd")
        inputs = os.path.join(work, "tool_inputs")
        os.makedirs(inputs, exist_ok=True)
        tool_log = os.path.join(work, "get_pep.log")
        # get_cds_from_assembly.py pairs files by base name, so it gets links with a shared name.
        link_fna = os.path.join(inputs, f"{self.stem}.genomic.fna.gz")
        link_gff = os.path.join(inputs, f"{self.stem}.genomic.gff.gz")
        # Links are recreated if they exist from an interrupted attempt.
        for link, target in ((link_fna, genome), (link_gff, annotation)):
            if os.path.lexists(link):
                os.remove(link)
            os.symlink(target, link)
        cds_command = [self.args.python, self.args.get_cds, "--assembly", link_fna, "--gff", link_gff,
                       "--out", work + os.sep]
        self.record["commands"]["get_cds_from_assembly"] = quote(cds_command)
        before = set(os.listdir(work))
        code, _ = run(cds_command, tool_log, cwd=work)
        if code != 0:
            self.fail("CDS extraction", f"exit code {code}, see get_pep.log")
        with open(tool_log, encoding="utf-8", errors="replace") as handle:
            version = re.search(r"get_cds_from_assembly\.py version (\S+?)\.?\s", handle.read())
        if version:
            self.tools["get_cds_from_assembly"] = version.group(1)
        # The tool names its output after the (lowercased) input, so look for the new .cds.fasta.
        cds = [name for name in set(os.listdir(work)) - before if name.lower().endswith(".cds.fasta")]
        if len(cds) != 1:
            self.fail("CDS extraction", f"expected 1 CDS file, found {len(cds)}; see get_pep.log")
        cds_path = os.path.join(work, cds[0])
        pep_command = [self.args.python, self.args.transeq, "--in", cds_path, "--out", work]
        self.record["commands"]["transeq"] = quote(pep_command)
        before = set(os.listdir(work))
        code, _ = run(pep_command, tool_log, cwd=work)
        if code != 0:
            self.fail("translation", f"exit code {code}, see get_pep.log")
        new = sorted(set(os.listdir(work)) - before)
        # Prefer a new file with "pep" as a name part (not e.g. Peperomia); otherwise any new FASTA.
        peps = [n for n in new if re.search(r"(^|[._-])pep([._-]|$)", n, re.IGNORECASE)] or \
               [n for n in new if n.lower().endswith((".fasta", ".fa", ".faa"))]
        if len(peps) != 1:
            self.fail("translation", f"expected 1 protein file, found {len(peps)}; see get_pep.log")
        staged_cds = os.path.join(self.stage, self.final_names["cds"])
        staged_pep = os.path.join(self.stage, self.final_names["proteins"])
        shutil.move(cds_path, staged_cds)
        shutil.move(os.path.join(work, peps[0]), staged_pep)
        # The links aren't needed once extraction is done.
        shutil.rmtree(inputs)
        n_cds, n_pep = count_fasta(staged_cds), count_fasta(staged_pep)
        if n_cds == 0 or n_pep == 0:
            self.fail("extraction", "empty CDS or protein file")
        self.record["counts"].update(cds=n_cds, proteins=n_pep)
        if n_cds != n_pep:
            self.record["warnings"].append(f"CDS ({n_cds}) and protein ({n_pep}) counts differ")
        # Every transcript in the annotation should give one CDS.
        n_transcripts = self.record["counts"].get("transcripts")
        if n_transcripts is not None and n_cds != n_transcripts:
            self.record["warnings"].append(f"CDS count ({n_cds}) differs from the number of "
                                           f"transcripts in the annotation ({n_transcripts})")
        return staged_pep

    # Step 7: move the staged GFF, CDS and protein files into the output directory. All targets
    # are checked first, so either everything moves or nothing does. Sizes and SHA-256 checksums
    # of the final files are recorded for the README. The extraction working directory isn't
    # published: its log is moved into gemoma_tmp, where it is archived with the rest, and the
    # directory with its remaining contents is deleted.
    def publish(self, genome):
        """Move the staged files into the output directory; nothing is overwritten."""
        moves = [(os.path.join(self.stage, name), os.path.join(self.out, name))
                 for name in self.final_names.values()]
        # Check every target first, then move, so a conflict never leaves a partial result.
        for _, target in moves:
            if os.path.lexists(target):
                self.fail("publish", f"output already exists: {target}")
        for source, target in moves:
            os.rename(source, target)
        work = os.path.join(self.tmp, "get_pep_wd")
        if os.path.isdir(work):
            tool_log = os.path.join(work, "get_pep.log")
            if os.path.isfile(tool_log):
                os.rename(tool_log, os.path.join(self.tmp, "get_pep.log"))
            shutil.rmtree(work)
        files = [("genome_sequence", genome)] + \
                [(role, os.path.join(self.out, name)) for role, name in self.final_names.items()]
        self.record["files"] = [{"role": role, "name": os.path.basename(path),
                                 "size": os.path.getsize(path), "sha256": sha256(path)}
                                for role, path in files]

    # ---------------- cleaning up and archiving ----------------

    # GeMoMa creates GeMoMa_temp in the directory its commands are started from (here
    # gemoma_tmp) and leaves it behind when a command fails. It can take a lot of disk space,
    # enough to make the following runs fail, so it is never kept: this is called after a
    # success, after a failure or interruption, and for an earlier gemoma_tmp that is moved aside.
    def remove_gemoma_temp(self, base):
        temp = os.path.join(base, "GeMoMa_temp")
        if not os.path.isdir(temp):
            return
        shutil.rmtree(temp, ignore_errors=True)
        if os.path.exists(temp):
            self.record["warnings"].append(f"GeMoMa_temp could not be removed completely: {temp}")

    # Delete a working directory after it has been archived. Files written by Docker belong to
    # root, so sudo is used if deleting fails. As a safeguard, only <ACC>_GeMoMa and busco
    # directories below the output directory are ever deleted here.
    def remove_tree(self, path):
        name = os.path.basename(path)
        if not (name.endswith("_GeMoMa") or name == "busco") or not inside(path, self.out) \
                or os.path.realpath(path) == os.path.realpath(self.out):
            raise StepError(f"refusing to delete {path}")
        try:
            shutil.rmtree(path)
        except OSError:
            subprocess.run(["sudo", "-n", "rm", "-rf", "--", path], check=True)

    # Zip the directory <parent>/<name> as <archive>, with <name>/ as the top directory inside
    # the zip. The zip is written under a temporary name and only gets its final name after an
    # integrity test and after its number of entries matches the files and directories on disk
    # (+1 for the top directory itself). The directory itself is left in place.
    def zip_directory(self, parent, name, archive):
        label = os.path.basename(archive)
        if os.path.lexists(archive):
            raise StepError(f"{label} exists already")
        partial = os.path.join(parent, f".{label}.partial.{os.getpid()}")
        try:
            code = subprocess.run([self.args.zip, "-r", "-q", "-y", os.path.basename(partial), name],
                                  cwd=parent).returncode
            if code != 0:
                raise StepError(f"zip of {name} failed (exit code {code})")
            if subprocess.run(["unzip", "-tqq", partial], stdout=subprocess.DEVNULL).returncode != 0:
                raise StepError(f"integrity check of {label} failed")
            entries = subprocess.run(["unzip", "-Z1", partial], stdout=subprocess.PIPE,
                                     universal_newlines=True).stdout.splitlines()
            on_disk = sum(len(dirs) + len(files)
                          for _, dirs, files in os.walk(os.path.join(parent, name))) + 1
            if len(entries) != on_disk:
                raise StepError(f"{label} has {len(entries)} entries, {name} has {on_disk}")
            os.rename(partial, archive)
        finally:
            if os.path.exists(partial):
                os.remove(partial)

    # GeMoMa writes its GFF files uncompressed. Every .gff file in the working directory (the
    # unfiltered predictions per reference, the reference and final annotations, and the files
    # in filtered/, finalized/ and exons/) is compressed with pigz to .gff.gz and tested.
    # BUSCO's directory is left out; it is packed as a whole by tar_busco(). Returns the number
    # of files compressed.
    def compress_gffs(self, directory):
        count = 0
        for root, dirs, files in os.walk(directory):
            if root == directory:
                dirs[:] = [d for d in dirs if d not in ("busco", "GeMoMa_temp")]
            for name in sorted(files):
                path = os.path.join(root, name)
                if not name.endswith(".gff") or os.path.islink(path):
                    continue
                if os.path.lexists(path + ".gz"):
                    raise StepError(f"{name}.gz exists already in {os.path.basename(root)}")
                code = subprocess.run([self.args.pigz, "-p", str(self.args.threads), path]).returncode
                if code != 0 or os.path.exists(path) or not os.path.isfile(path + ".gz"):
                    raise StepError(f"pigz failed for {name} (exit code {code})")
                if subprocess.run([self.args.pigz, "-t", path + ".gz"]).returncode != 0:
                    raise StepError(f"{name}.gz failed the pigz test")
                count += 1
        return count

    # BUSCO's output consists of many files, written by Docker as root, and can take 1-2 GB. It is
    # packed into busco.tar.gz inside the working directory (tar, compressed with pigz), and the
    # busco directory is deleted once that archive has been verified: it must pass pigz -t, and
    # tar must list as many entries as there are files and directories on disk (+1 for busco/
    # itself). The archive is written under a temporary name until then. Ownership is handed to
    # the current user first (-h changes links themselves, never the files they point to), so
    # that every file can be read; if that isn't permitted, packing is still tried.
    # Returns True if busco.tar.gz was written.
    def tar_busco(self, directory):
        busco = os.path.join(directory, "busco")
        if not os.path.isdir(busco):
            return False
        subprocess.run(["sudo", "-n", "chown", "-R", "-h", f"{os.getuid()}:{os.getgid()}", "--", busco],
                       stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        archive = os.path.join(directory, "busco.tar.gz")
        if os.path.lexists(archive):
            raise StepError("busco.tar.gz exists already")
        partial = os.path.join(directory, f".busco.tar.gz.partial.{os.getpid()}")
        try:
            with open(partial, "wb") as out:
                tar = subprocess.Popen(["tar", "-c", "-f", "-", "busco"], cwd=directory,
                                       stdout=subprocess.PIPE)
                pigz = subprocess.Popen([self.args.pigz, "-c", "-p", str(self.args.threads)],
                                        stdin=tar.stdout, stdout=out)
                tar.stdout.close()
                codes = (pigz.wait(), tar.wait())
            if any(codes):
                raise StepError(f"packing busco failed (tar exit code {codes[1]}, pigz {codes[0]})")
            if subprocess.run([self.args.pigz, "-t", partial]).returncode != 0:
                raise StepError("busco.tar.gz failed the pigz test")
            listing = subprocess.run(["tar", "-t", "-z", "-f", partial], stdout=subprocess.PIPE,
                                     universal_newlines=True)
            entries = listing.stdout.splitlines()
            on_disk = sum(len(dirs) + len(files) for _, dirs, files in os.walk(busco)) + 1
            if listing.returncode != 0 or len(entries) != on_disk:
                raise StepError(f"busco.tar.gz has {len(entries)} entries, busco has {on_disk}")
            os.rename(partial, archive)
        finally:
            if os.path.exists(partial):
                os.remove(partial)
        self.remove_tree(busco)
        return True

    # Step 8 (after success only): archive the working directory.
    #   1. delete GeMoMa_temp
    #   2. rename gemoma_tmp to <ACC>_GeMoMa, so the zip contains <ACC>_GeMoMa/ as its top directory
    #   3. compress the GFF files with pigz
    #   4. pack the BUSCO output into <ACC>_GeMoMa/busco.tar.gz and delete the busco directory
    #   5. zip <ACC>_GeMoMa, verify the zip and delete the directory
    # If any part fails, the directory is kept as it is at that point and the run still counts as
    # a success, with a warning, because the annotation itself is complete.
    def archive(self):
        """Compress and pack the working directory as <ACC>_GeMoMa.zip, then delete it."""
        name = f"{self.accession}_GeMoMa"
        directory = os.path.join(self.out, name)
        archive = os.path.join(self.out, f"{name}.zip")
        info = {"name": f"{name}.zip", "status": "failed"}
        try:
            self.remove_gemoma_temp(self.tmp)
            os.rename(self.tmp, directory)
            info["gff_files_compressed"] = self.compress_gffs(directory)
            info["busco_archive"] = self.tar_busco(directory)
            # Only a verified zip gets its final name, and only then is the directory deleted.
            self.zip_directory(self.out, name, archive)
            self.remove_tree(directory)
            info.update(status="ok", size=os.path.getsize(archive), sha256=sha256(archive))
        except (StepError, OSError, subprocess.CalledProcessError) as error:
            info["message"] = str(error)
            self.record["warnings"].append(f"archiving failed ({error}); working files kept in {name}")
        self.record["archive"] = info

    # ---------------- whole run ----------------

    # Run all steps for this genome sequence. A gemoma_tmp left by an earlier failed run is moved
    # aside (never deleted, except for its GeMoMa_temp) so the new run starts clean. "step"
    # always names the current step, so a failure is recorded with where it happened. On failure
    # or interruption, the JSON record is written with status "failed" and gemoma_tmp is kept for
    # inspection, again without GeMoMa_temp.
    def execute(self):
        if os.path.isdir(self.tmp):
            previous = f"{self.tmp}.previous_{datetime.datetime.now():%Y%m%d_%H%M%S}"
            os.rename(self.tmp, previous)
            self.remove_gemoma_temp(previous)
            self.record["warnings"].append(f"earlier gemoma_tmp moved to {os.path.basename(previous)}")
        # gemoma_tmp/busco must exist before GeMoMa and BUSCO write into gemoma_tmp.
        os.makedirs(self.busco_dir, exist_ok=True)
        step = "genome"
        try:
            genome, action = self.prepare_genome(dry_run=False)
            self.record["input"]["action"] = action
            log(f"  {self.accession}: genome sequence {action}")
            if self.args.assembly_stats:
                step = "seqkit stats"
                self.assembly_stats(genome)
            step = "GeMoMaPipeline"
            log(f"  {self.accession}: GeMoMaPipeline with {len(self.references)} references")
            self.gemoma_pipeline(genome)
            step = "BUSCO prefilter"
            table = self.busco("prefilter_protein", os.path.join(self.tmp, "predicted_proteins.fasta"),
                               self.accession, "protein")
            if not table:
                self.fail("BUSCO prefilter", "no full_table.tsv found")
            step = "optimizer"
            thresholds = self.optimize(table)
            log(f"  {self.accession}: thresholds {thresholds} at max_busco_loss "
                f"{self.record['optimizer']['final_max_busco_loss']:g}")
            step = "GAF"
            filtered = self.gaf(thresholds)
            step = "AnnotationFinalizer"
            finalized = self.finalize(genome, filtered)
            step = "gffread"
            annotation = self.add_exons(finalized)
            log(f"  {self.accession}: {self.record['counts']['exons']} exon features added")
            step = "extraction"
            proteins = self.extract(genome, annotation)
            step = "BUSCO protein"
            self.busco("protein", proteins, f"{self.accession}_final", "protein")
            if self.args.genome_busco:
                step = "BUSCO genome"
                self.busco("genome", genome, f"{self.accession}_genome", "genome")
            step = "publish"
            self.publish(genome)
        except BaseException as error:
            # StepError and OSError are expected kinds of failure. Any other Exception is a bug or
            # an unforeseen situation; it is recorded in the same way, so that one genome sequence
            # can't stop the whole batch. KeyboardInterrupt and SystemExit mean the run was
            # stopped (Ctrl+C or a termination signal, see main()); they are recorded and passed on.
            interrupted = isinstance(error, (KeyboardInterrupt, SystemExit))
            if interrupted:
                message = "interrupted"
            elif isinstance(error, (StepError, OSError)):
                message = str(error)
            else:
                message = f"unexpected {type(error).__name__}: {error}"
            self.remove_gemoma_temp(self.tmp)
            self.record.update(status="failed", failed_step=step, message=message, finished=now())
            try:
                self.write_record()
            except OSError as write_error:
                message += f"; the JSON record could not be written ({write_error})"
            if interrupted:
                raise
            raise StepError(message)
        # Success: write the record and README, archive gemoma_tmp, then write both again so
        # they include the archive's name, size and checksum.
        self.record.update(status="success", finished=now())
        self.write_record()
        self.archive()
        self.write_record()

    # Write the JSON record (and, after success, the README) via a temporary file and an atomic
    # rename, so an interrupted write never leaves a half-written record behind.
    def write_record(self):
        os.makedirs(self.out, exist_ok=True)
        partial = f"{self.json_path}.partial"
        with open(partial, "w", encoding="utf-8") as handle:
            json.dump(self.record, handle, indent=2)
            handle.write("\n")
        os.replace(partial, self.json_path)
        if self.record["status"] == "success":
            with open(f"{self.readme_path}.partial", "w", encoding="utf-8") as handle:
                handle.write(readme(self.record))
            os.replace(f"{self.readme_path}.partial", self.readme_path)


# The optimizer's search grid from the command line, as stored in the JSON record.
def grid(args):
    return {name: {"start": getattr(args, f"{name}_start"), "stop": getattr(args, f"{name}_stop"),
                   "step": getattr(args, f"{name}_step")}
            for name in ("spa", "iaa", "paa", "lpm")}


# ----------------------------------------------------------------------------------------
# README
# ----------------------------------------------------------------------------------------

# Build README.md from a JSON record. Every value comes from the record, so the README and
# the JSON always agree. Missing values are shown as "not available"; the publication
# references are placeholders to be filled in later.
def readme(r):
    na = "not available"

    def value(v):
        if v is None or v == "":
            return na
        return f"{v:,}" if isinstance(v, int) else str(v)

    stats = r.get("assembly_stats") or {}
    counts = r.get("counts") or {}
    t = r.get("thresholds") or {}

    # Thresholds as they appear in the GAF filter: 10 rather than 10.0.
    def threshold(key):
        return na if t.get(key) is None else f"{t[key]:g}"

    busco = r.get("busco") or {}
    lines = [
        f"# {r['taxon'].replace('_', ' ')} — {r['accession']}",
        "",
        f"Order: {value(r.get('order'))} · Annotation: {r['annotation_version']} "
        f"(GeMoMa pipeline, {value((r.get('finished') or '')[:10])})",
        "",
        "## Files",
        "",
        "| File | Size (bytes) | SHA-256 |",
        "| --- | --- | --- |",
    ]
    for item in r.get("files", []):
        lines.append(f"| {item['name']} | {item['size']:,} | `{item['sha256']}` |")
    archive = r.get("archive") or {}
    if archive.get("status") == "ok":
        lines.append(f"| {archive['name']} | {archive['size']:,} | `{archive['sha256']}` |")
    lines += [
        "",
        "## Genome sequence",
        "",
        f"Sequences: {value(stats.get('number_of_sequences'))} · "
        f"Total length: {value(stats.get('total_length'))} bp · "
        f"Sequence N50: {value(stats.get('N50'))} bp · L50: {value(stats.get('L50'))} · "
        f"Longest sequence: {value(stats.get('longest_sequence'))} bp · "
        f"GC: {value(stats.get('GC_percent'))}%",
        "",
    ]
    genome_input = r.get("input") or {}
    if genome_input.get("rewrapped"):
        lines += [f"The FASTA file was rewrapped with seqkit to {genome_input['line_width']} characters "
                  f"per line (longest line in the input: {genome_input['longest_line']:,}); the "
                  f"sequences are unchanged.", ""]
    lines += [
        "## Annotation",
        "",
        f"Genes: {value(counts.get('genes'))} · Transcripts: {value(counts.get('transcripts'))} · "
        f"Exons: {value(counts.get('exons'))} · "
        f"CDSs: {value(counts.get('cds'))} · Proteins: {value(counts.get('proteins'))}",
        "",
        "Exon features were derived from the CDS features with gffread; no UTRs are annotated.",
        "",
        f"Gene IDs: `{r['gene_id_prefix']}<number>`, transcripts `.1`, `.2`, …",
        "",
        f"## Completeness (BUSCO, `{os.path.basename(str(busco.get('lineage')))}`)",
        "",
        "```",
        f"Genome:  {value(busco.get('genome'))}",
        f"Protein: {value(busco.get('protein'))}",
        "```",
        "",
        "## Method",
        "",
        f"References ({len(r.get('references', []))}): "
        + ", ".join(ref["basename"] for ref in r.get("references", [])),
        "",
        f"GAF thresholds: score/aa ≥ {threshold('score/aa')}, iAA > {threshold('iAA')}, "
        f"pAA > {threshold('pAA')}, lpm ≥ {threshold('lpm')} · "
        f"fixed: score ≥ {FIXED_FILTER['score']}, aa ≥ {FIXED_FILTER['aa']}, complete models only · "
        f"sumWeight ≥ {r['sumWeight']['value']}",
        "",
    ]
    # Report the final BUSCO loss limit and the levels that failed before it.
    attempts = r.get("optimizer", {}).get("attempts", [])
    failed = [f"{a['max_busco_loss']:g}" for a in attempts if a["result"] != "ok"]
    final = r.get("optimizer", {}).get("final_max_busco_loss")
    lines.append(f"BUSCO loss limit: {value(final if final is None else f'{final:g}')}"
                 + (f" (no thresholds found at {', '.join(failed)})" if failed else " (default)"))
    if r.get("warnings"):
        lines += ["", "Notes: " + "; ".join(r["warnings"])]
    note = (f"Paths under `gemoma_tmp` refer to the working directory, archived as "
            f"`{r['accession']}_GeMoMa.zip`.")
    if archive.get("status") == "ok" and archive.get("busco_archive"):
        note += (" In the archive, the GFF files are gzip-compressed (`.gff.gz`) and the BUSCO "
                 "output is packed in `busco.tar.gz`.")
    lines += ["", "## Tool calls", "", note, "", "```"]
    for key, command in r.get("commands", {}).items():
        for item in command if isinstance(command, list) else [command]:
            lines.append(f"# {key}")
            lines.append(item)
    lines += ["```", "", "## Tool versions", ""]
    for key, version in r.get("tools", {}).items():
        lines.append(f"- {key}: {version}")
    lines += ["", "## References", "",
              "Genome sequence publication: not available yet",
              "",
              "Database citation: not available yet",
              "",
              "Methods shared by all accessions: see the database README.", ""]
    return "\n".join(lines)


# ----------------------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------------------

# Command-line options. Defaults match the v1 settings, with tool paths under /vol/data/tools.
# Relative paths are made absolute at the end, because several tools run in other
# working directories.
def parse_args():
    p = argparse.ArgumentParser(description="GeMoMa annotation wrapper, version 2.",
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--assembly", help="one genome sequence (FASTA, gzipped or not)")
    source.add_argument("--mapping", help="TSV: path, order[, taxon, accession, version]")
    p.add_argument("--order", help="plant order (with --assembly)")
    p.add_argument("--taxon", help="taxon, e.g. Digitalis_purpurea (with --assembly)")
    p.add_argument("--accession", help="accession, e.g. GCA_978657495.1 (with --assembly)")
    p.add_argument("--annotation-version", required=True,
                   help="annotation version, e.g. v1; a mapping column overrides it")
    p.add_argument("--references-dir", default="references", help="directory with the reference files")
    p.add_argument("--references-mapping", default=None,
                   help="TSV: order<TAB>basename (default: <references-dir>/references_mapping.tsv)")
    p.add_argument("--alternative_output_dir", "--alternative-output-dir", dest="alternative_output_dir",
                   help="write results to <dir>/<ACCESSION> instead of the genome sequence's directory")
    p.add_argument("--in-place", action="store_true",
                   help="rename/compress the input genome sequence itself instead of copying it")
    p.add_argument("--assembly-stats", action="store_true", help="run seqkit stats first")
    p.add_argument("--fasta-line-width", type=int, default=80,
                   help="rewrap the genome sequence with seqkit to this width if any sequence line "
                        "is longer (80 leaves files from NCBI as they are)")
    p.add_argument("--genome-busco", action="store_true", help="also run BUSCO in genome mode")
    p.add_argument("--dry-run", action="store_true", help="check inputs and show what would run")
    p.add_argument("--run-log", default=None, help="run log (default: ./gemoma_run_<timestamp>.log)")
    p.add_argument("--min-free-gb", type=float, default=0,
                   help="skip a genome sequence if less than this many GB are free where its "
                        "output goes (0: no check)")
    p.add_argument("--threads", type=int, default=28)
    p.add_argument("--min-heap", default="32G")
    p.add_argument("--max-heap", default="220G")
    p.add_argument("--gemoma-jar", default="/vol/data/tools/GeMoMa/GeMoMa-1.9.jar")
    p.add_argument("--optimizer", default="/vol/data/tools/optimize_filter_v2.py")
    p.add_argument("--get-cds", default="/vol/data/tools/Genomic_file_wrangler/get_cds_from_assembly.py")
    p.add_argument("--transeq", default="/vol/data/tools/transeq/transeq.py")
    p.add_argument("--busco-image", default="ezlabgva/busco:v6.1.0_cv2")
    p.add_argument("--busco-lineage", default="/vol/data/tools/embryophyta_odb12.2")
    p.add_argument("--docker-mount", default="/vol/data", help="directory mounted into the BUSCO container")
    p.add_argument("--python", default="python", help="Python for the optimizer and extraction tools")
    p.add_argument("--gffread", default="gffread", help="gffread, adds the exon features")
    p.add_argument("--seqkit", default="seqkit")
    p.add_argument("--pigz", default="pigz")
    p.add_argument("--zip", default="zip")
    # Optimizer search grid; the defaults are those of optimize_filter_v2.py
    # (score/aa 0.2-5, iAA and pAA 0.1-0.9, lpm 0-100; start and stop are both included).
    for name, start, stop, step in (("spa", 0.2, 5, 0.2), ("iaa", 0.1, 0.9, 0.05),
                                    ("paa", 0.1, 0.9, 0.05), ("lpm", 0, 100, 5)):
        for part, value in (("start", start), ("stop", stop), ("step", step)):
            p.add_argument(f"--{name}-{part}", dest=f"{name}_{part}", type=float, default=value,
                           help=f"optimizer grid: {name} {part}")
    args = p.parse_args()
    if args.assembly and not args.order:
        p.error("--assembly needs --order")
    if args.mapping and (args.order or args.taxon or args.accession):
        p.error("--order, --taxon and --accession are for --assembly; use mapping columns instead")
    if args.mapping and not os.path.isfile(args.mapping):
        p.error(f"mapping file not found: {args.mapping}")
    if args.threads < 1:
        p.error("--threads must be at least 1")
    if args.min_free_gb < 0:
        p.error("--min-free-gb can't be negative")
    if args.fasta_line_width < 1:
        p.error("--fasta-line-width must be at least 1")
    try:
        normalize_version(args.annotation_version)
    except ValueError as error:
        p.error(str(error))
    args.references_dir = os.path.abspath(args.references_dir)
    args.references_mapping = os.path.abspath(
        args.references_mapping or os.path.join(args.references_dir, "references_mapping.tsv"))
    for name in ("gemoma_jar", "optimizer", "get_cds", "transeq"):
        setattr(args, name, os.path.abspath(getattr(args, name)))
    # Programs given as a path (./bin/gffread) rather than a name found on PATH (gffread).
    for name in ("python", "gffread", "seqkit", "pigz", "zip"):
        if os.sep in getattr(args, name):
            setattr(args, name, os.path.abspath(getattr(args, name)))
    args.docker_mount = os.path.abspath(args.docker_mount)
    args.busco_lineage = os.path.abspath(args.busco_lineage)
    return args


# Checks that apply to the whole run: tool files, the BUSCO lineage, programs on PATH and, for
# a real run, that the BUSCO Docker image is available. Any problem stops the run before
# anything is changed.
def check_setup(args):
    problems = []
    for label, path in (("GeMoMa JAR", args.gemoma_jar), ("optimizer", args.optimizer),
                        ("get_cds_from_assembly.py", args.get_cds), ("transeq.py", args.transeq),
                        ("references mapping", args.references_mapping)):
        if not os.path.isfile(path):
            problems.append(f"{label} not found: {path}")
    if not os.path.isdir(args.busco_lineage):
        problems.append(f"BUSCO lineage not found: {args.busco_lineage}")
    needed = ["java", args.python, args.gffread, args.seqkit, args.pigz, args.zip, "unzip", "gzip",
              "tar", "docker", "sudo"]
    for tool in needed:
        if shutil.which(tool) is None:
            problems.append(f"not found on PATH: {tool}")
    if not args.dry_run and not problems:
        # BUSCO is started through sudo hours into the run, when a password typed at the start
        # has expired. "sudo docker" must therefore work without a password (sudo -n).
        def works(command):
            return subprocess.run(command, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                  stderr=subprocess.DEVNULL).returncode == 0
        if not works(["sudo", "-n", "docker", "image", "inspect", args.busco_image]):
            if works(["sudo", "-n", "docker", "--version"]):
                problems.append(f"BUSCO image not available (sudo docker pull {args.busco_image})")
            else:
                problems.append("'sudo -n docker' doesn't work: sudo asks for a password. BUSCO runs "
                                "through 'sudo docker' hours into the run, so it must work without "
                                "one (NOPASSWD)")
    return problems


# Version information for the JSON record and README. Scripts and the GeMoMa JAR are
# identified by file name plus the start of their SHA-256 checksum, which pins the exact file
# even when it carries no version number. BUSCO's version is asked from the container.
def tool_versions(args):
    def checksum(path):
        return f"{os.path.basename(path)} (sha256 {sha256(path)[:16]})" if os.path.isfile(path) else "not found"
    versions = {
        "gemoma_wrapper": VERSION,
        "GeMoMa": checksum(args.gemoma_jar),
        "java": tool_output(["java", "-version"]),
        "BUSCO": args.busco_image,
        "optimizer": checksum(args.optimizer),
        "get_cds_from_assembly": checksum(args.get_cds),
        "transeq": checksum(args.transeq),
        "gffread": tool_output([args.gffread, "--version"]),
        "python": tool_output([args.python, "--version"]),
        "pigz": tool_output([args.pigz, "--version"]),
        "zip": tool_output([args.zip, "-v"], contains="This is Zip"),
    }
    if not args.dry_run:
        versions["BUSCO"] = (f"{args.busco_image}: "
                             + tool_output(["sudo", "-n", "docker", "run", "--rm", args.busco_image,
                                            "busco", "--version"]))
    versions["seqkit"] = tool_output([args.seqkit, "version"])
    return versions


# Handler for termination signals: raising SystemExit lets the running step stop its tool and
# execute() clean up (GeMoMa_temp) and write the record, as after Ctrl+C.
def stop_on_signal(signum, frame):
    raise SystemExit(128 + signum)


# Validate everything first (inputs, tools, references, output directories), then process the
# genome sequences one after another. Each uses all threads, so they run sequentially; a
# failure is logged and the batch continues with the next one.
def main():
    global LOG_HANDLE
    args = parse_args()

    entries, errors = read_inputs(args)
    problems = check_setup(args)
    references = read_references(args.references_mapping, args.references_dir) \
        if os.path.isfile(args.references_mapping) else {}
    outputs = {}
    for entry in entries:
        out = (os.path.join(os.path.abspath(args.alternative_output_dir), entry["accession"])
               if args.alternative_output_dir else os.path.dirname(entry["path"]))
        outputs.setdefault(out, []).append(entry["accession"])
    # GeMoMa needs its own directory per genome sequence, so two inputs may not share one.
    for out, accessions in outputs.items():
        if len(accessions) > 1:
            errors.append(f"several genome sequences share the output directory {out}: "
                          f"{', '.join(accessions)}; use --alternative_output_dir or separate directories")
    if problems or errors:
        for message in problems + errors:
            print(f"Error: {message}", file=sys.stderr)
        return 2
    if not entries:
        print("Error: no genome sequences to process", file=sys.stderr)
        return 2

    if not args.dry_run:
        # The run log is opened only for real runs. A default name with a timestamp must not
        # exist yet; an explicitly given --run-log is appended to, so batches can share one.
        run_log = args.run_log or f"gemoma_run_{datetime.datetime.now():%Y%m%d_%H%M%S}.log"
        if os.path.exists(run_log) and not args.run_log:
            print(f"Error: run log already exists: {run_log}", file=sys.stderr)
            return 2
        LOG_HANDLE = open(run_log, "a", encoding="utf-8")
        # Ctrl+C raises KeyboardInterrupt by itself. kill (SIGTERM) and a closed terminal (SIGHUP)
        # would end the wrapper without any clean-up, so they get the handler above. A signal
        # that is being ignored, as SIGHUP under nohup, stays ignored.
        for number in (signal.SIGTERM, signal.SIGHUP):
            if signal.getsignal(number) != signal.SIG_IGN:
                signal.signal(number, stop_on_signal)
    tools = tool_versions(args)

    log(f"gemoma_wrapper {VERSION}{' (dry run)' if args.dry_run else ''}: {len(entries)} genome sequences")
    log(f"references: {args.references_mapping}")
    for key, version in tools.items():
        log(f"  {key}: {version}")

    counts = {"success": 0, "skipped": 0, "failed": 0, "would_run": 0}
    interrupted = False
    for index, entry in enumerate(entries, start=1):
        # Each genome sequence gets its own copy of the version table, because the extraction
        # step may add the version reported by get_cds_from_assembly.py.
        job = Run(entry, args, references, dict(tools))
        label = f"[{index}/{len(entries)}] {job.taxon} {job.accession} {job.version}"
        # Order of checks: already finished -> skip; preflight problem -> fail without changes;
        # dry run -> only report the plan; otherwise run every step.
        if job.finished_before():
            log(f"{label}: already finished, skipped")
            counts["skipped"] += 1
            continue
        problems = job.preflight()
        if problems:
            log(f"{label}: FAILED before starting: {'; '.join(problems)}")
            counts["failed"] += 1
            continue
        if args.dry_run:
            _, action = job.prepare_genome(dry_run=True)
            log(f"{label}: would run in {job.out}")
            log(f"  genome sequence: {action}")
            log(f"  references ({len(job.references)}, sumWeight >= {job.sumweight}): "
                + ", ".join(os.path.basename(r) for r in job.references))
            log(f"  gene ID prefix: {job.prefix}")
            counts["would_run"] += 1
            continue
        log(f"{label}: started in {job.out}")
        try:
            job.execute()
            archive = job.record["archive"] or {}
            log(f"{label}: success; protein BUSCO {job.record['busco']['protein']}"
                + ("" if archive.get("status") == "ok" else "; WARNING: archiving failed"))
            counts["success"] += 1
        except StepError as error:
            log(f"{label}: FAILED: {error}; gemoma_tmp kept for inspection, without GeMoMa_temp")
            counts["failed"] += 1
        except Exception as error:
            # Raised after the steps themselves, e.g. while writing the record of a finished run.
            log(f"{label}: FAILED: unexpected {type(error).__name__}: {error}; check {job.out}")
            counts["failed"] += 1
        except (KeyboardInterrupt, SystemExit):
            # Ctrl+C or a termination signal: stop the whole batch here.
            log(f"{label}: INTERRUPTED; check {job.out}")
            interrupted = True
            break

    summary = ", ".join(f"{key} {value}" for key, value in counts.items() if value)
    if interrupted:
        log("stopped before the batch was finished" + (f"; so far: {summary}" if summary else ""))
    else:
        log(f"done: {summary}")
    if LOG_HANDLE:
        LOG_HANDLE.close()
    if interrupted:
        return 130
    return 1 if counts["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
