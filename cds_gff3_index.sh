#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  cds_gff3_index.sh -f genome.fa -a annotation.gff3 [-o index_prefix] [-t threads]

What it does:
  1) Clean GFF3 (strip "gene:" / "transcript:" prefixes) -> annotation.cleaned.gff3
  2) Convert CDS-only GFF3 to GTF with exon features (CDS blocks become exons)
  3) Extract splice sites and exons (HISAT2 helper scripts)
  4) Build HISAT2 index with --ss/--exon
  5) If get_gene_length_from_gtf.py / gtf2bed are found next to this script, also output gene_length.* and gene.bed

Outputs:
  - annotation.cds_as_exon.gtf
  - splicesites.tsv, exons.tsv
  - HISAT2 index: <index_prefix>.*
  - (optional) gene_length.* and gene.bed

Requirements:
  bash, python3, hisat2 (hisat2-build + hisat2_extract_* scripts).

EOF
}

FASTA=""
GFF=""
PREFIX=""
THREADS=8

while getopts ":f:a:o:t:h" opt; do
  case $opt in
    f) FASTA="$OPTARG";;
    a) GFF="$OPTARG";;
    o) PREFIX="$OPTARG";;
    t) THREADS="$OPTARG";;
    h) usage; exit 0;;
    \?) echo "Invalid option: -$OPTARG" >&2; usage; exit 1;;
    :) echo "Option -$OPTARG requires an argument." >&2; usage; exit 1;;
  esac
done

if [[ -z "${FASTA}" || -z "${GFF}" ]]; then
  usage; exit 1;
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASENAME=$(basename "${FASTA}")
if [[ -z "${PREFIX}" ]]; then
  PREFIX="${BASENAME%.*}_hisat2"
fi

echo "REF: ${FASTA}"
echo "GFF: ${GFF}"
echo "Index prefix: ${PREFIX}"
echo "Threads: ${THREADS}"

# 1) Clean GFF3
CLEAN_GFF="${GFF%.gff3}.cleaned.gff3"
if [[ "${GFF}" == "${CLEAN_GFF}" ]]; then
  CLEAN_GFF="${GFF}.cleaned"
fi
echo -e "\n[1/5] Clean GFF3 -> ${CLEAN_GFF}"
sed 's#gene:##g; s#transcript:##g' "${GFF}" > "${CLEAN_GFF}"

# 2) Converter (embed python here so the script is self-contained)
# write converter to a temp file next to outputs
CONVERTER="cds_to_gtf.py"
cat > "${CONVERTER}" <<'PYEOF'
#!/usr/bin/env python3
import sys, argparse
def parse_attrs(attr_str):
    d = {}
    for kv in attr_str.strip().split(';'):
        if not kv: continue
        if '=' in kv:
            k, v = kv.split('=', 1)
        elif ' ' in kv:
            k, v = kv.split(' ', 1)
        else:
            k, v = kv, ''
        d[k.strip()] = v.strip()
    return d

def gtf_attrs(attrs_dict):
    return ' '.join([f'{k} "{v}";' for k,v in attrs_dict.items()])

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-i','--input', required=True)
    ap.add_argument('-o','--output', required=True)
    ap.add_argument('--keep-cds', action='store_true')
    args = ap.parse_args()

    gene_of_tx = {}
    tx_info = {}
    cds_by_tx = {}

    with open(args.input, 'r', encoding='utf-8', errors='ignore') as fin:
        for line in fin:
            if not line.strip() or line.startswith('#'): continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9: continue
            seqid, source, ftype, start, end, score, strand, phase, attr = fields
            try:
                start = int(start); end = int(end)
            except: 
                continue
            attrs = parse_attrs(attr)
            ft = ftype.lower()
            if ft in ('mrna','transcript'):
                tx_id = attrs.get('ID') or attrs.get('transcript_id') or ''
                parent_gene = attrs.get('Parent') or attrs.get('gene_id') or ''
                if not tx_id or not parent_gene: 
                    continue
                gene_of_tx[tx_id] = parent_gene
                tx_info[tx_id] = (seqid, source, strand)
            elif ft == 'cds':
                parent = attrs.get('Parent','')
                if ',' in parent:
                    parent = parent.split(',')[0]
                tx_id = parent or attrs.get('transcript_id','')
                if not tx_id: 
                    continue
                cds_by_tx.setdefault(tx_id, []).append((start, end, phase, source, seqid, score))

    for tx_id in list(cds_by_tx.keys()):
        if tx_id not in gene_of_tx:
            gene_of_tx[tx_id] = tx_id + ".gene"
            tx_info.setdefault(tx_id, (cds_by_tx[tx_id][0][4], "unknown", '+'))

    with open(args.output, 'w', encoding='utf-8') as fout:
        for tx_id, cds_list in cds_by_tx.items():
            cds_list_sorted = sorted(cds_list, key=lambda x: (x[4], x[0], x[1]))
            seqid = cds_list_sorted[0][4]
            source = cds_list_sorted[0][3]
            strand = tx_info.get(tx_id, (None, None, '+'))[2]
            gene_id = gene_of_tx.get(tx_id, tx_id + ".gene")
            exon_number = 1
            for (s, e, phase, _src, _sid, _score) in cds_list_sorted:
                attr = gtf_attrs({'gene_id': gene_id, 'transcript_id': tx_id, 'exon_number': str(exon_number)})
                out = [seqid, source, 'exon', str(s), str(e), '.', strand, '.', attr]
                fout.write('\t'.join(out) + '\n')
                exon_number += 1
            if args.keep_cds:
                for (s, e, phase, _src, _sid, score) in cds_list_sorted:
                    phase_out = '.' if phase == '.' else str(phase)
                    attr = gtf_attrs({'gene_id': gene_id, 'transcript_id': tx_id})
                    out = [seqid, source, 'CDS', str(s), str(e), score if score else '.', strand, phase_out, attr]
                    fout.write('\t'.join(out) + '\n')

if __name__ == '__main__':
    main()
PYEOF
chmod +x "${CONVERTER}"

GTF_OUT="annotation.cds_as_exon.gtf"
echo -e "\n[2/5] Convert CDS-only GFF3 -> GTF: ${GTF_OUT}"
python3 "${CONVERTER}" -i "${CLEAN_GFF}" -o "${GTF_OUT}"

# 3) Extract splice sites and exons
echo -e "\n[3/5] Extract splice sites/exons"
hisat2_extract_splice_sites.py "${GTF_OUT}" > splicesites.tsv
hisat2_extract_exons.py        "${GTF_OUT}" > exons.tsv
echo "splicesites.tsv lines: $(wc -l < splicesites.tsv || true)"
echo "exons.tsv lines:       $(wc -l < exons.tsv || true)"

# 4) Build HISAT2 index
echo -e "\n[4/5] Build HISAT2 index"
echo "RUN: hisat2-build -p ${THREADS} --ss splicesites.tsv --exon exons.tsv ${FASTA} ${PREFIX}"
hisat2-build -p "${THREADS}" --ss splicesites.tsv --exon exons.tsv "${FASTA}" "${PREFIX}"

# 5) Optional downstream files if helper scripts exist alongside this script
echo -e "\n[5/5] Optional: gene length & gene.bed"
if [[ -f "${SCRIPT_DIR}/get_gene_length_from_gtf.py" ]]; then
  echo "RUN: python ${SCRIPT_DIR}/get_gene_length_from_gtf.py -g ${GTF_OUT} -p gene_length"
  python "${SCRIPT_DIR}/get_gene_length_from_gtf.py" -g "${GTF_OUT}" -p "gene_length" || true
else
  echo "NOTE: ${SCRIPT_DIR}/get_gene_length_from_gtf.py not found; skipping."
fi

if [[ -f "${SCRIPT_DIR}/gtf2bed" ]]; then
  echo "RUN: perl ${SCRIPT_DIR}/gtf2bed ${GTF_OUT} > gene.bed"
  perl "${SCRIPT_DIR}/gtf2bed" "${GTF_OUT}" > gene.bed || true
else
  echo "NOTE: ${SCRIPT_DIR}/gtf2bed not found; skipping."
fi

echo -e "\nDone."
