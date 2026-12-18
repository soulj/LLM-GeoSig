# Trimmed Agilent and Illumina fixtures from real GEO files.
# Usage: python make_text_fixtures.py <fixsrc dir> <fix dir>
import gzip, os, random, sys

src, out = sys.argv[1], sys.argv[2]
random.seed(1)


def lines(path):
    with gzip.open(path, "rt") as f:
        return f.read().splitlines()


def write(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.GzipFile(path, "wb", mtime=0) as f:
        f.write(("\n".join(rows) + "\n").encode())


# Agilent: 4 samples, the 10 header lines, 40 control spots, and every spot of 300 probes
ag = os.path.join(src, "GSE102110")
gsms = sorted(f for f in os.listdir(ag) if f.endswith(".txt.gz"))[:4]
first = lines(os.path.join(ag, gsms[0]))
cols = first[9].split("\t")
ctrl, name = cols.index("ControlType"), cols.index("ProbeName")
data = [l.split("\t") for l in first[10:] if l.startswith("DATA")]
controls = [r[1] for r in data if r[ctrl] != "0"][:40]
probes = set(random.sample(sorted({r[name] for r in data if r[ctrl] == "0"}), 300))
keep = set(controls) | {r[1] for r in data if r[ctrl] == "0" and r[name] in probes}
for g in gsms:
    ls = lines(os.path.join(ag, g))
    write(os.path.join(out, "mock_agilent/GSE102110", g), ls[:10] + [l for l in ls[10:] if l.split("\t")[1] in keep])
with open(os.path.join(out, "mock_agilent/GSE102110/platform.tsv"), "w") as f:
    f.write("gse\tgpl\tmaker\tn_samples\tn_without_raw\nGSE102110\tGPL17077\tAgilent\t4\t0\n")
with open(os.path.join(out, "mock_agilent/agilent_probes.txt"), "w") as f:
    f.write("\n".join(sorted(probes)) + "\n")

# The same files with a scanner-made grid, so only the slide barcode names the design
d = os.path.join(out, "mock_agilent/GSE102110_scanner_grid")
for i, g in enumerate(gsms):
    ls = lines(os.path.join(out, "mock_agilent/GSE102110", g))
    if i < 2:
        h, v = ls[1].split("\t"), ls[2].split("\t")
        slide = v[h.index("FeatureExtractor_ArrayName")]
        v[h.index("Grid_Name")] = slide + "_grid (from grid_file)"
        v[h.index("FeatureExtractor_DesignFileName")] = slide + "_grid.csv"
        ls[2] = "\t".join(v)
    write(os.path.join(d, g), ls)
with open(os.path.join(d, "platform.tsv"), "w") as f:
    f.write("gse\tgpl\tmaker\tn_samples\tn_without_raw\nGSE102110\tGPL17077\tAgilent\t4\t0\n")

# Illumina: the first 4 samples and 1,200 probes, enough to match columns by correlation
il = os.path.join(src, "GSE103656")
raw = lines(os.path.join(il, "non_normalized.txt.gz"))
header = raw[0].rstrip("\t").split("\t")
rows = [l.rstrip("\t").split("\t") for l in raw[1:] if l.startswith("ILMN_")]

sm = lines(os.path.join(il, "series_matrix.txt.gz"))
begin = sm.index("!series_matrix_table_begin")
end = sm.index("!series_matrix_table_end")
table = [l.split("\t")[:5] for l in sm[begin + 1:end]]

# The submitter's matrix only has the detected probes, so pick from those
in_matrix = {r[0].strip('"') for r in table[1:]}
probe_ids = set(random.sample([r[0] for r in rows if r[0] in in_matrix], 1200))
body = [r[:9] for r in rows if r[0] in probe_ids]  # ID_REF + 4 x (signal, detection)
keep_gsms = [g.strip('"') for g in table[0][1:]]
matrix = sm[:begin + 1] + ["\t".join(table[0])] + ["\t".join(r) for r in table[1:] if r[0].strip('"') in probe_ids] + sm[end:]

samples = [l for l in open(os.path.join(il, "samples.tsv")).read().splitlines()]
samples = samples[:1] + [l for l in samples[1:] if l.split("\t")[0] in keep_gsms]

for name, head in [("GSE103656", header[:9]),
                   # Labels of the first two samples swapped, so labels and data disagree
                   ("GSE103656_swapped", [header[0], header[3], header[4], header[1], header[2]] + header[5:9])]:
    d = os.path.join(out, "mock_illumina", name)
    write(os.path.join(d, "non_normalized.txt.gz"), ["\t".join(head)] + ["\t".join(r) for r in body])
    write(os.path.join(d, "series_matrix.txt.gz"), matrix)
    with open(os.path.join(d, "samples.tsv"), "w") as f:
        f.write("\n".join(samples) + "\n")
    with open(os.path.join(d, "platform.tsv"), "w") as f:
        f.write("gse\tgpl\tmaker\tn_samples\tn_without_raw\nGSE103656\tGPL10558\tIllumina\t4\t0\n")
with open(os.path.join(out, "mock_illumina/illumina_probes.txt"), "w") as f:
    f.write("\n".join(sorted(probe_ids)) + "\n")

# Illumina BeadStudio per-sample files: 4 samples and 600 probes
ps = os.path.join(src, "GSE20613")
gsms = sorted(f for f in os.listdir(ps) if f.startswith("GSM"))[:4]
ids = [l.split("\t") for l in lines(os.path.join(ps, "probe_ids.tsv.gz"))]
addr2id = {a: i for i, a in ids[1:]}
first = [l.split("\t") for l in lines(os.path.join(ps, gsms[0]))]
addresses = set(random.sample(sorted(r[1] for r in first[1:] if r[1] in addr2id), 600))
d = os.path.join(out, "mock_illumina", "GSE20613")
for g in gsms:
    ls = lines(os.path.join(ps, g))
    write(os.path.join(d, g), ls[:1] + [l for l in ls[1:] if l.split("\t")[1] in addresses])
write(os.path.join(d, "probe_ids.tsv.gz"), ["\t".join(ids[0])] + ["\t".join(r) for r in ids[1:] if r[1] in addresses])
with open(os.path.join(d, "platform.tsv"), "w") as f:
    f.write("gse\tgpl\tmaker\tn_samples\tn_without_raw\nGSE20613\tGPL6102\tIllumina\t4\t0\n")
with open(os.path.join(out, "mock_illumina/illumina_persample_probes.txt"), "w") as f:
    f.write("\n".join(sorted(addr2id[a] for a in addresses)) + "\n")

# A series matrix alone: 4 samples and 5,000 probes, the fewest the fallback takes
sm = lines(os.path.join(src, "GSE88895", "series_matrix.txt.gz"))
begin = sm.index("!series_matrix_table_begin")
end = sm.index("!series_matrix_table_end")
table = [l.split("\t")[:5] for l in sm[begin + 1:end]]
ids = [r[0].strip('"') for r in table[1:]]
mapped = [i for i in ids if i in probe_ids]
keep = set(mapped) | set(random.sample(sorted(set(ids) - probe_ids), 5000 - len(mapped)))
d = os.path.join(out, "mock_illumina", "GSE88895")
write(os.path.join(d, "series_matrix.txt.gz"),
      sm[:begin + 1] + ["\t".join(table[0])] + ["\t".join(r) for r in table[1:] if r[0].strip('"') in keep] + sm[end:])
with open(os.path.join(d, "platform.tsv"), "w") as f:
    f.write("gse\tgpl\tmaker\tn_samples\tn_without_raw\treason\n"
            "GSE88895\tGPL10558\tseries matrix\t4\t6\tno ILMN_ probes or signal columns in the non-normalised file\n")
