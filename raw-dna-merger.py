#!/usr/bin/env python3
"""
Merge the raw DNA files of one person into a single file. Runs offline.

Reads 23andMe, AncestryDNA, FamilyTreeDNA, MyHeritage, LivingDNA, tellmeGen,
Genes for Good, Illumina GSA reports and VCF files (plain, .gz, .bz2 or .zip)
and writes one file in the 23andMe layout, which y-haplogroup-predictor.py,
mt-haplogroup-predictor.py and archaic-dna-detector.py read like any other.

Method
  Files that share rsIDs but not positions use another genome build; their
  markers are moved to the positions the other files give for the same rsID.
  A file whose heterozygous calls are on the opposite strand is complemented.
  Where files disagree the majority call is kept; without a majority the marker
  becomes a no-call and is listed in <output>.conflicts.tsv. Files that agree
  at less than 95% of their shared markers are refused as different people.
"""

import argparse
import bz2
import collections
import gzip
import io
import itertools
import os
import sys
import zipfile
import zlib

__version__ = "1.0.0"

BASES = frozenset("ACGT")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
NO_CALL = {"", "-", "--", "0", "00", "N", "NN", ".", "..", "?", "??", "NC"}
CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
CHROM_INDEX = {c: i for i, c in enumerate(CHROMS)}
CHROM_INDEX.update({"23": 22, "24": 23, "25": 22, "XY": 22, "PAR": 22, "26": 24, "M": 24})
HAPLOID = {23, 24}
# Room for the longest chromosome in a marker key
SPAN = 1 << 28

ID_COLUMNS = {"rsid", "rs id", "rsid(s)", "name", "snp", "snp name", "snpid", "snp id", "marker", "id", "rs"}
CHROM_COLUMNS = {"chromosome", "chr", "chrom", "#chrom", "chromosome name"}
POS_COLUMNS = {"position", "pos", "bp", "base pair", "base pair position", "coordinate", "physical position", "start"}
GENOTYPE_COLUMNS = {"genotype", "result", "call", "gt", "genotypes", "alleles"}

VENDOR_HINTS = [
    ("merged raw dna", "merged file"),
    ("23andme", "23andMe"),
    ("ancestrydna", "AncestryDNA"),
    ("myheritage", "MyHeritage"),
    ("famfinder", "FamilyTreeDNA"),
    ("familytreedna", "FamilyTreeDNA"),
    ("living dna", "LivingDNA"),
    ("genes for good", "Genes for Good"),
    ("tellmegen", "tellmeGen"),
    ("sano genetics", "Sano Genetics"),
    ("nebula genomics", "Nebula Genomics"),
    ("dante labs", "Dante Labs"),
]

BUILD_HINTS = [
    ("grch38", 38), ("build 38", 38), ("build38", 38), ("hg38", 38), ("b38", 38),
    ("grch37", 37), ("build 37", 37), ("build37", 37), ("hg19", 37), ("hs37d5", 37), ("b37", 37), ("human_g1k_v37", 37),
    ("build 36", 36), ("build36", 36), ("ncbi36", 36), ("hg18", 36),
]

CONTIG_1_LENGTH = {249250621: 37, 248956422: 38}
# The chrM of UCSC hg19 is numbered differently from the rCRS that every other source uses.
HG19_MT_LENGTH = 16571

SAME_PERSON = 0.95
MIN_SHARED = 100
MIN_SHARED_IDS = 50


class RawFile:
    def __init__(self, path):
        self.path = path
        self.vendor = None
        self.kind = "table"
        self.build = None
        self.hg19_mt = False
        self.calls = {}
        self.ids = {}
        self.conflicting = set()
        self.unplaced = {}
        self.dropped = 0
        self.flipped = False
        self.mixed = 0.0

    @property
    def source(self):
        return self.vendor or ("VCF" if self.kind == "vcf" else "unrecognised vendor")

    def add(self, chrom, pos, snp_id, genotype):
        """Store a call as two sorted letters; keys sort by chromosome and position, SNPs apart from indels."""
        if snp_id in (".", "--"):
            snp_id = ""
        if chrom is None or not 0 < pos < SPAN:
            if snp_id:
                self.unplaced[snp_id] = genotype
            return
        key = (chrom * SPAN + pos) * 2 + (genotype[0] in "DI")
        if key in self.conflicting:
            return
        if self.calls.setdefault(key, genotype) != genotype:
            del self.calls[key]
            self.conflicting.add(key)
            return
        if snp_id and not self.ids.get(key, "").startswith("rs"):
            self.ids[key] = snp_id


def open_text(path):
    with open(path, "rb") as f:
        magic = f.read(4)
    if magic[:2] == b"\x1f\x8b":
        raw = gzip.open(path, "rb")
    elif magic[:3] == b"BZh":
        raw = bz2.open(path, "rb")
    elif magic == b"PK\x03\x04":
        archive = zipfile.ZipFile(path)
        members = [m for m in archive.infolist()
                   if not m.is_dir() and not os.path.basename(m.filename).startswith(".")
                   and "__MACOSX" not in m.filename]
        if not members:
            raise ValueError("zip archive contains no files")
        member = max(members, key=lambda m: m.file_size)
        with archive.open(member) as probe:
            inner = probe.read(2)
        raw = archive.open(member)
        if inner == b"\x1f\x8b":
            raw = gzip.GzipFile(fileobj=raw)
    else:
        raw = open(path, "rb")
    head = raw.peek(2)[:2] if hasattr(raw, "peek") else b""
    encoding = "utf-16" if head in (b"\xff\xfe", b"\xfe\xff") else "utf-8-sig"
    return io.TextIOWrapper(raw, encoding=encoding, errors="replace", newline=None)


def chrom_index(text):
    c = text.strip().strip('"').upper()
    return CHROM_INDEX.get(c[3:] if c.startswith("CHR") else c)


def parse_genotype(text, chrom):
    """Two sorted letters (bases, or D and I for indels), or None for a no-call."""
    g = text.upper()
    for ch in " /|;:\"'":
        g = g.replace(ch, "")
    if g in NO_CALL:
        return None
    if len(g) == 2 and chrom in HAPLOID:
        g = g.strip("0-N")
    if len(g) == 1:
        g *= 2
    if len(g) == 2 and (BASES.issuperset(g) or set(g) <= {"D", "I"}):
        return "".join(sorted(g))
    return None


def split_fields(line):
    if "\t" in line:
        return [f.strip().strip('"').strip() for f in line.split("\t")]
    if "," in line:
        return [f.strip() for f in line.replace('"', "").split(",")]
    return line.split()


def map_columns(fields):
    cols = {}
    for i, name in enumerate(f.lower().lstrip("#").replace("_", " ").strip() for f in fields):
        if name in ID_COLUMNS:
            cols.setdefault("id", i)
        elif name in CHROM_COLUMNS:
            cols.setdefault("chrom", i)
        elif name in POS_COLUMNS or name.startswith("position"):
            cols.setdefault("pos", i)
        elif name in GENOTYPE_COLUMNS:
            cols.setdefault("gt", i)
        elif name.replace(" ", "").startswith("allele1"):
            cols.setdefault("a1", i)
        elif name.replace(" ", "").startswith("allele2"):
            cols.setdefault("a2", i)
    if "chrom" in cols and "pos" in cols and ("gt" in cols or "a1" in cols):
        return cols
    return None


def guess_columns(fields):
    if len(fields) >= 4 and fields[2].isdigit():
        if len(fields) == 4:
            return {"id": 0, "chrom": 1, "pos": 2, "gt": 3}
        return {"id": 0, "chrom": 1, "pos": 2, "a1": 3, "a2": 4}
    return None


def note_header(sample, text):
    low = text.lower()
    if sample.vendor is None:
        sample.vendor = next((vendor for key, vendor in VENDOR_HINTS if key in low), None)
    if sample.build is None:
        sample.build = next((build for key, build in BUILD_HINTS if key in low), None)
    if low.startswith("##contig="):
        length = next((p[7:] for p in low.rstrip(">").split(",") if p.startswith("length=")), "")
        length = int(length) if length.isdigit() else 0
        sample.build = CONTIG_1_LENGTH.get(length, sample.build)
        sample.hg19_mt = sample.hg19_mt or length == HG19_MT_LENGTH


def vcf_call(fields, column):
    """Genotype of a VCF row, or None for no-calls, filtered rows and indels."""
    if fields[6] not in ("PASS", ".", "", "RefCall") or len(fields[3]) != 1:
        return None
    names = fields[8].split(":")
    values = fields[column].split(":")
    if "GT" not in names or names.index("GT") >= len(values):
        return None
    alleles = [fields[3].upper()] + fields[4].upper().split(",")
    parts = values[names.index("GT")].replace("|", "/").split("/")
    try:
        called = [alleles[int(p)] for p in parts]
    except (ValueError, IndexError):
        return None
    if len(called) > 2 or any(a not in BASES for a in called):
        return None
    return "".join(sorted(called * 2 if len(called) == 1 else called))


def read_file(path, vcf_sample=None):
    sample = RawFile(path)
    cols = None
    column = None
    with open_text(path) as f:
        for raw in f:
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            if cols is None and (line.startswith("##fileformat=VCF") or line.startswith("#CHROM")):
                sample.kind = "vcf"
            if sample.kind == "vcf":
                if line.startswith("##"):
                    note_header(sample, line)
                    continue
                fields = line.split("\t")
                if line.startswith("#CHROM"):
                    names = fields[9:]
                    if not names:
                        raise ValueError("VCF has no sample columns")
                    if vcf_sample is not None and vcf_sample not in names:
                        raise ValueError(f"sample {vcf_sample} not in VCF ({', '.join(names[:5])}...)")
                    if vcf_sample is None and len(names) > 1:
                        raise ValueError(f"VCF holds {len(names)} samples; choose one with --sample")
                    column = 9 + (names.index(vcf_sample) if vcf_sample else 0)
                    continue
                if column is None or len(fields) <= column or not fields[1].isdigit():
                    continue
                chrom = chrom_index(fields[0])
                if chrom is None or (chrom == 24 and sample.hg19_mt):
                    continue
                call = vcf_call(fields, column)
                if call:
                    sample.add(chrom, int(fields[1]), fields[2].split(";")[0], call)
                continue

            if line.startswith("#") or cols is None:
                fields = split_fields(line.lstrip("#").strip())
                header = map_columns(fields)
                if header:
                    cols = header
                    continue
                if not line.startswith("#") and not line.startswith("["):
                    cols = guess_columns(fields)
                if cols is None or line.startswith("#"):
                    note_header(sample, line)
                    continue
            fields = split_fields(line)
            try:
                chrom = chrom_index(fields[cols["chrom"]])
                pos = fields[cols["pos"]]
                text = fields[cols["gt"]] if "gt" in cols else fields[cols["a1"]]
                if "gt" not in cols and cols.get("a2", len(fields)) < len(fields):
                    text += fields[cols["a2"]]
                snp_id = fields[cols["id"]] if "id" in cols else ""
            except IndexError:
                continue
            call = parse_genotype(text, chrom)
            if call:
                sample.add(chrom, int(pos) if pos.isdigit() else 0, snp_id, call)
    if not sample.calls and not sample.unplaced:
        raise ValueError("no genotype calls found")
    return sample


def complement(genotype):
    return "".join(sorted(genotype.translate(COMPLEMENT)))


def rs_positions(files):
    """Key of every rsID, leaving out mtDNA (numbered the same in every build)."""
    limit = 24 * SPAN * 2
    table = {}
    for f in files:
        for key, snp_id in f.ids.items():
            if key < limit and snp_id.startswith("rs"):
                table.setdefault(snp_id, key)
    return table


def agreement(a, b):
    """Shared SNPs, and how many of them are equal, equal on the opposite strand, or different."""
    if len(b.calls) < len(a.calls):
        a, b = b, a
    same = flipped = different = 0
    for key, call in a.calls.items():
        other = b.calls.get(key)
        if other is None:
            continue
        if other == call:
            same += 1
        elif not key & 1 and complement(other) == call:
            flipped += 1
        else:
            different += 1
    return same, flipped, different


def same_build(ref, other):
    a, b = rs_positions([ref]), rs_positions([other])
    shared = [snp_id for snp_id in a if snp_id in b]
    if len(shared) >= MIN_SHARED_IDS:
        return sum(a[i] == b[i] for i in shared) >= 0.5 * len(shared)
    # Without common rsIDs, equal positions only carry equal genotypes if the build is the same
    same, flipped, different = agreement(ref, other)
    shared = same + flipped + different
    if shared >= MIN_SHARED:
        return same + flipped >= SAME_PERSON * shared
    if ref.build and other.build:
        return ref.build == other.build
    raise ValueError(f"{other.path} and {ref.path} share too few markers to tell whether they use the same genome build")


def move_markers(f, table):
    """Give the markers of a file the positions that the table lists for their rsIDs."""
    calls, ids, unplaced = f.calls, f.ids, f.unplaced
    f.calls, f.ids, f.conflicting, f.unplaced = {}, {}, set(), {}
    limit = 24 * SPAN * 2
    for key, call in calls.items():
        if key >= limit:
            f.add(24, key // 2 % SPAN, ids.get(key, ""), call)
        elif ids.get(key) in table:
            f.add(*divmod(table[ids[key]] // 2, SPAN), ids[key], call)
        else:
            f.dropped += 1
    f.unplaced = unplaced


def align_files(files):
    """Bring all files to one build and one strand. Returns the build, or None if no file states it."""
    ref = next((f for build in (37, 38) for f in files if f.build == build), files[0])
    matching = [f for f in files if f is ref or same_build(ref, f)]
    build = ref.build or next((f.build for f in matching if f.build), None)
    table = rs_positions(matching)
    for f in files:
        if f not in matching:
            if not any(i in table for i in f.ids.values()):
                raise ValueError(f"{f.path} uses another genome build than {ref.path} and has no rsIDs to match them by")
            move_markers(f, table)
        for snp_id, call in f.unplaced.items():
            if snp_id in table:
                f.add(*divmod(table[snp_id] // 2, SPAN), snp_id, call)
            else:
                f.dropped += 1
    for f in files:
        if f is ref:
            continue
        direct = opposite = 0
        for key, call in f.calls.items():
            # Only these heterozygous calls show their strand
            if call in ("AC", "AG", "CT", "GT") and key in ref.calls:
                direct += ref.calls[key] == call
                opposite += ref.calls[key] == complement(call)
        if opposite >= 20 and opposite > 0.9 * (direct + opposite):
            f.calls = {key: call if key & 1 else complement(call) for key, call in f.calls.items()}
            f.flipped = True
        elif opposite >= 20 and opposite > 0.05 * (direct + opposite):
            f.mixed = opposite / (direct + opposite)
    return build


def merge(files):
    """Merged calls by key (None where the files disagree without a majority), and the disagreeing keys."""
    merged = {}
    conflicts = []
    for key in sorted(set().union(*(f.calls for f in files))):
        calls = [f.calls[key] for f in files if key in f.calls]
        if len(set(calls)) == 1:
            merged[key] = calls[0]
            continue
        # Calls that differ only by strand count as one; the most frequent spelling is kept
        votes = collections.Counter(calls if key & 1 else (min(c, complement(c)) for c in calls))
        if len(votes) > 1:
            conflicts.append(key)
        (winner, n), *rest = votes.most_common(2)
        if rest and rest[0][1] == n:
            merged[key] = None
            continue
        spellings = [c for c in calls if c == winner or (not key & 1 and complement(c) == winner)]
        merged[key] = collections.Counter(spellings).most_common(1)[0][0]
    return merged, conflicts


def marker(key, files):
    """rsID, chromosome and position of a key."""
    ids = [f.ids[key] for f in files if key in f.ids]
    chrom, pos = divmod(key // 2, SPAN)
    return next((i for i in ids if i.startswith("rs")), ids[0] if ids else "."), CHROMS[chrom], pos


def spell(key, call):
    if call is None:
        return "--"
    return call[0] if key // 2 // SPAN in HAPLOID and call[0] == call[1] else call


def write_output(path, files, build, merged):
    # No file names in the header: they often contain the person's name
    sources = ", ".join(f"{f.source} ({len(f.calls)} calls)" for f in files)
    with open(path + ".tmp", "w", encoding="utf-8") as out:
        out.write(f"# Merged raw DNA file, written by raw-dna-merger.py {__version__}\n")
        out.write(f"# Positions: reference build {build}\n" if build else "# Positions: reference build not stated by the sources\n")
        out.write(f"# Sources: {sources}\n")
        out.write("# rsid\tchromosome\tposition\tgenotype\n")
        for key, call in merged.items():
            snp_id, chrom, pos = marker(key, files)
            out.write(f"{snp_id}\t{chrom}\t{pos}\t{spell(key, call)}\n")
    os.replace(path + ".tmp", path)


def write_conflicts(path, files, merged, conflicts):
    with open(path + ".tmp", "w", encoding="utf-8") as out:
        out.write("\t".join(["rsid", "chromosome", "position"] + [os.path.basename(f.path) for f in files] + ["merged"]) + "\n")
        for key in conflicts:
            snp_id, chrom, pos = marker(key, files)
            calls = [spell(key, f.calls.get(key)) for f in files]
            out.write("\t".join([snp_id, chrom, str(pos)] + calls + [spell(key, merged[key])]) + "\n")
    os.replace(path + ".tmp", path)


def clean_path(text):
    text = text.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in "'\"":
        text = text[1:-1]
    return os.path.expanduser(text.replace("\\ ", " "))


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Merge the raw DNA files of one person (23andMe, AncestryDNA, FTDNA, MyHeritage, LivingDNA, "
                    "VCF, ...) into one file with more SNPs, offline.")
    ap.add_argument("files", nargs="*", help="two or more raw data files (.txt/.csv/.vcf, optionally .gz/.bz2/.zip)")
    ap.add_argument("-o", "--out", default="merged-raw-dna.txt", help="merged file (default: merged-raw-dna.txt)")
    ap.add_argument("--force", action="store_true", help="replace the output if it exists")
    ap.add_argument("--sample", help="sample column to read from a multi-sample VCF")
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = ap.parse_args(argv)

    paths = [clean_path(f) for f in args.files]
    if not paths:
        try:
            while True:
                entered = input(f"Path to raw DNA file {len(paths) + 1} (Enter when done): ")
                if not entered.strip():
                    break
                paths.append(clean_path(entered))
        except EOFError:
            pass
    if len(paths) < 2:
        ap.error("give at least two files")
    report = os.path.splitext(args.out)[0] + ".conflicts.tsv"
    for i, path in enumerate(paths):
        if not os.path.isfile(path):
            ap.error(f"{path}: file not found")
        if any(os.path.samefile(path, other) for other in paths[:i]):
            ap.error(f"{path} is given twice")
        for target in (args.out, report):
            if os.path.exists(target) and os.path.samefile(path, target):
                ap.error(f"{target} is one of the input files; choose another name with -o")
    if not args.force:
        for target in (args.out, report):
            if os.path.exists(target):
                ap.error(f"{target} already exists; choose another name with -o or replace it with --force")

    files = []
    for path in paths:
        try:
            files.append(read_file(path, args.sample))
        except (OSError, ValueError, zipfile.BadZipFile, EOFError, zlib.error, RuntimeError) as e:
            print(f"error: {path}: {getattr(e, 'strerror', None) or e}", file=sys.stderr)
            return 1
    try:
        stated = [f.build for f in files]
        build = align_files(files)
    except ValueError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1

    rows = []
    for a, b in itertools.combinations(files, 2):
        same, flipped, different = agreement(a, b)
        shared = same + flipped + different
        if shared >= MIN_SHARED and same + flipped < SAME_PERSON * shared:
            print(f"error: {a.path} and {b.path} agree at only {(same + flipped) / shared:.1%} of {shared:,} shared "
                  "markers, so they are from different people; nothing was written", file=sys.stderr)
            return 1
        text = f"{(same + flipped) / shared:.2%} of {shared:,} shared markers" if shared else "no shared markers"
        if flipped:
            text += f", {flipped:,} of them on opposite strands"
        if shared < MIN_SHARED:
            text += " (too few to confirm that they are from the same person)"
        rows.append((a.path, b.path, text))

    merged, conflicts = merge(files)
    try:
        write_output(args.out, files, build, merged)
        if conflicts:
            write_conflicts(report, files, merged, conflicts)
        elif os.path.exists(report):
            os.remove(report)
    except OSError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1

    counts = collections.Counter(key for f in files for key in f.calls)
    for f, own_build in zip(files, stated):
        only = sum(counts[key] == 1 for key in f.calls)
        print(f.path)
        print(f"  Source        {f.source}, " + (f"build {own_build}" if own_build else "build not stated"))
        print(f"  Calls         {len(f.calls):,}, {only:,} of them only in this file")
        if f.dropped:
            print(f"  Left out      {f.dropped:,} markers on another build or without a position, whose rsID no other file has")
        if f.flipped:
            print(f"  Strand        opposite to {next(x for x in files if not x.flipped).path}, complemented")
        if f.mixed:
            print(f"  Warning       {f.mixed:.0%} of its calls are on the opposite strand, so markers found only in this file "
                  "may be reported on the wrong strand")
        if f.hg19_mt:
            print("  Left out      mtDNA, which this VCF numbers by hg19 chrM; run mt-haplogroup-predictor.py on it directly")
        print()
    print("Agreement")
    for a, b, text in rows:
        print(f"  {a} and {b}: {text}")
    called = sum(call is not None for call in merged.values())
    largest = max(len(f.calls) for f in files)
    print(f"\nMerged          {called:,} calls, {called - largest:,} more than the largest file")
    if conflicts:
        settled = sum(merged[key] is not None for key in conflicts)
        print(f"Disagreements   {len(conflicts):,}: {settled:,} settled by majority, {len(conflicts) - settled:,} left as no-calls ({report})")
    print(f"Wrote           {args.out}")
    if any(f.kind == "vcf" for f in files):
        print("\nPositions that a VCF leaves out were not filled in with the reference allele. "
              "For the mtDNA haplogroup, run mt-haplogroup-predictor.py on the VCF as well.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
