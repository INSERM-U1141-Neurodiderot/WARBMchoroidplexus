"""A6/A7 - RAB3GAP1 allele-specific expression (c.68G>A) and exon structure from the RNA-seq BAMs.

Produces the data behind Fig. 1b (percentage of RAB3GAP1 reads carrying the paternal
c.68G>A allele in each library) and Fig. 1c (RNA-seq coverage over RAB3GAP1, maternal deletion
of exons 12-17), plus the exon-chain / protein-consequence checks quoted in the Results.
No plotting code for Fig. 1b-c existed in the original sessions (the published panels were
made by the sequencing team); this script only makes the data available.

Inputs
  --bam-dir DIR   directory with the 9 STAR/Eoulsan BAMs + indexes
                  (filtered_mapper_results_<sample>.bam and .bai or .bam.bai; an optional
                  8+3 hex prefix "xxxxxxxx-xxx-" from the analysis export is tolerated).
                  The BAMs are not stored in this repository (GEO).
  Each BAM is reduced to a small per-library cache (results/analysis/rab3gap1_bam_cache/<lib>.npz),
  so the BAMs can be processed one at a time (libraries already cached are skipped) and the
  summary can be rebuilt from the cache alone (--bam-dir omitted).

Outputs (results/analysis/)
  rab3gap1_bam_summary.xlsx      sheets: c68_allele, libraries, exons, junctions, protein_consequence
  rab3gap1_depth_per_base.csv.gz per-base depth over chr2:135,052,289-135,176,667 for the 9
                                 libraries (positions with depth > 0 in at least one library)
  Reference copies of both files: data/derived/ (so Fig. 1b-c can be drawn without the BAMs).

Source: scripts/recovered/A6_A7_BAM_c68_allele_and_RAB3GAP1_exon_structure.py, session 8039902e
cells 536 (library dictionary), 539 (read parsing: flags 0x904 skipped; per-position base counts
from M/=/X CIGAR operations; junctions (last exonic base, first exonic base), 1-based),
540 (main junctions = total count >= 50 over the 9 libraries), 541 (exon chain), 543 (control
consensus sequence, CDS from c.1 = 135,052,479 - 67, translation, consequence of deleting
consensus exons 11-16 = RefSeq exons 12-17) and 544-545 (mapping of the consensus exons to
the RefSeq NM_012233.3 exons, fetched from NCBI E-utilities).

Deviations from the verbatim cells
  * per-library results are cached in .npz files instead of being kept in memory;
  * all library IDs found in the BAM header are kept (the cell kept only the first one);
  * extra columns at c.68 (not in the verbatim code): an "mpileup-like" count that also
    skips duplicate / QC-fail reads (flag 0x704 + 0x904) and bases with base quality < 13
    (samtools mpileup defaults; the Methods state that mpileup was used);
  * the NCBI step (cells 544-545) uses urllib instead of requests and needs network access; with --no-refseq or when offline the
    RefSeq exon numbers are set to consensus number + 1 (the mapping found in cell 545) and
    flagged as "assumed".
"""
import argparse
import collections
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "analysis"
CACHE = RES / "rab3gap1_bam_cache"

REG = ('2', 135052289, 135176667)          # cell 539 (1-based closed interval used for fetch)
C68 = 135052479                            # c.68 (genomic, GRCh38, chr2)
BASES = "ACGTN"
# cell 536: library -> sample name in the BAM file name
LIBS = {'CL1_1': 'Control-cell-line11', 'CL1_4': 'Control-cell-line14', 'CL1_5': 'Control-cell-line15',
        'CL2_1': 'Control-cell-line21', 'CL2_4': 'Control-cell-line24', 'CL2_5': 'Control-cell-line25',
        'P_3': 'Patient-cells3', 'P_4': 'Patient-cells4', 'P_5': 'Patient-cells5'}
GROUP = {'CL1': 'CTR1', 'CL2': 'CTR2', 'P': 'Patient'}   # labels of the Fig. 1b-c panels


# ----------------------------------------------------------------------------- BAM -> cache
def find_bams(bam_dir):
    out = {}
    for lib, name in LIBS.items():
        hits = sorted(Path(bam_dir).glob(f"*filtered_mapper_results_{name}.bam"))
        if not hits:
            continue
        bam = hits[0]
        stem = bam.name[:-4]
        idx = [p for p in (bam.with_name(stem + ".bai"), bam.with_name(bam.name + ".bai")) if p.exists()]
        if not idx:   # exported files keep a different hash prefix on the index
            idx = sorted(Path(bam_dir).glob(f"*filtered_mapper_results_{name}.bai"))
        if not idx:
            sys.exit(f"no index for {bam}")
        out[lib] = (bam, idx[0])
    return out


def parse_bam(bam, bai):
    """Cell 539, plus mpileup-like counts at c.68."""
    import bamnostic as bs
    b = bs.AlignmentFile(str(bam), 'rb', index_filename=str(bai))
    text = b.text.decode() if isinstance(b.text, bytes) else b.text
    sid = sorted(set(re.findall(r'reads_(\d+[a-z]?)_file', text)))
    start = REG[1]
    L = REG[2] - REG[1] + 1
    base = np.zeros((L + 2000, len(BASES)), dtype=np.int32)   # margin: reads overlapping the end
    offset = start - 1000                                      # array index = pos - offset
    junc = collections.Counter()
    strand = collections.Counter()
    c68_mp = collections.Counter()
    n = 0
    for r in b.fetch(*REG):
        if r.flag & 0x904:
            continue
        n += 1
        strand['-' if r.flag & 16 else '+'] += 1
        pos = r.reference_start
        q = 0
        seq = r.query_sequence
        qual = None
        for op, l in r.cigartuples:
            if op in (0, 7, 8):
                for k in range(l):
                    p1 = pos + k + 1
                    i = p1 - offset
                    if 0 <= i < base.shape[0]:
                        base[i, BASES.index(seq[q + k]) if seq[q + k] in BASES else 4] += 1
                    if p1 == C68 and not (r.flag & 0x700):
                        if qual is None:
                            qual = r.query_qualities
                        if qual is None or qual[q + k] >= 13:
                            c68_mp[seq[q + k]] += 1
                pos += l
                q += l
            elif op == 1 or op == 4:
                q += l
            elif op == 2:
                pos += l
            elif op == 3:
                junc[(pos, pos + l + 1)] += 1     # (last exonic base, first exonic base) 1-based
                pos += l
    keep = slice(start - offset, REG[2] - offset + 1)
    return dict(sid=sid, n=n, plus=strand['+'], minus=strand['-'],
                base=base[keep], junc=np.array([(a, c, v) for (a, c), v in junc.items()], dtype=np.int64).reshape(-1, 3),
                c68_mp=np.array([c68_mp[x] for x in BASES]))


def save_cache(lib, d):
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE / f"{lib}.npz", sid=np.array(d['sid']), n=d['n'], plus=d['plus'],
                        minus=d['minus'], base=d['base'], junc=d['junc'], c68_mp=d['c68_mp'])


def load_cache(lib):
    z = np.load(CACHE / f"{lib}.npz")
    return dict(sid=list(z['sid']), n=int(z['n']), plus=int(z['plus']), minus=int(z['minus']),
                base=z['base'], junc=collections.Counter({(int(a), int(c)): int(v) for a, c, v in z['junc']}),
                c68_mp=z['c68_mp'])


# ----------------------------------------------------------------------------- analysis
CODE = {'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M', 'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S', 'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T', 'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*', 'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K', 'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W', 'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R', 'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'}


def tr(s):
    return ''.join(CODE.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


def refseq_exons(offline):
    """Cells 544-545: RefSeq NM_012233.3 exon table and mRNA sequence (NCBI E-utilities)."""
    if offline:
        return None, None
    try:
        import urllib.request
        url = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
               '?db=nuccore&id=NM_012233.3&rettype=gb&retmode=text')
        g = urllib.request.urlopen(url, timeout=30).read().decode()
        ft = g.split('ORIGIN')[0]
        ex_ref = [(int(a), int(b)) for a, b in re.findall(r'\n     exon\s+(\d+)\.\.(\d+)', ft)]
        seq = ''.join(re.findall(r'[acgt]+', g.split('ORIGIN')[1])).upper()
        return ex_ref, seq
    except Exception as e:   # offline
        print("RefSeq fetch failed:", e)
        return None, None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--bam-dir', help='directory containing the BAM/BAI files')
    ap.add_argument('--no-refseq', action='store_true', help='skip the NCBI RefSeq exon mapping')
    ap.add_argument('--cache-only', action='store_true', help='only fill the per-library cache')
    args = ap.parse_args()

    if args.bam_dir:
        for lib, (bam, bai) in find_bams(args.bam_dir).items():
            if (CACHE / f"{lib}.npz").exists():
                print(lib, "cached, skipped")
                continue
            d = parse_bam(bam, bai)
            save_cache(lib, d)
            print(lib, d['sid'], d['n'], '+', d['plus'], '-', d['minus'])
    if args.cache_only:
        return
    missing = [lib for lib in LIBS if not (CACHE / f"{lib}.npz").exists()]
    if missing:
        sys.exit(f"libraries not yet processed: {missing} (run with --bam-dir)")
    res = {lib: load_cache(lib) for lib in LIBS}
    pos = np.arange(REG[1], REG[2] + 1)

    def cnt(lib, p):
        return res[lib]['base'][p - REG[1]]

    # ---- c.68 allele counts (Fig. 1b)
    rows = []
    for lib in LIBS:
        c = cnt(lib, C68)
        mp = res[lib]['c68_mp']
        depth = int(c.sum())
        rows.append({'library': lib, 'sample': LIBS[lib], 'group': GROUP[lib.split('_')[0]],
                     'library_ids_in_header': ','.join(res[lib]['sid']),
                     'position_chr2': C68, **{b: int(v) for b, v in zip(BASES, c)}, 'depth': depth,
                     'paternal_A_pct': 100 * c[0] / depth if depth else np.nan,
                     'reference_G_pct': 100 * c[2] / depth if depth else np.nan,
                     **{f'mpileup_like_{b}': int(v) for b, v in zip(BASES, mp)},
                     'mpileup_like_depth': int(mp.sum()),
                     'mpileup_like_paternal_A_pct': 100 * mp[0] / mp.sum() if mp.sum() else np.nan})
    c68 = pd.DataFrame(rows)
    libs = pd.DataFrame([{'library': lib, 'sample': LIBS[lib], 'group': GROUP[lib.split('_')[0]],
                          'library_ids_in_header': ','.join(res[lib]['sid']),
                          'reads_in_RAB3GAP1_region': res[lib]['n'], 'plus_strand': res[lib]['plus'],
                          'minus_strand': res[lib]['minus'],
                          'mean_depth_region': res[lib]['base'].sum(1).mean()} for lib in LIBS])

    # ---- junctions, exon chain (cells 540-541)
    J = collections.Counter()
    for lib in res:
        J.update(res[lib]['junc'])
    main_j = sorted([k for k, v in J.items() if v >= 50])
    ex = [(REG[1], main_j[0][0])] + [(main_j[i][1], main_j[i + 1][0]) for i in range(len(main_j) - 1)] + [(main_j[-1][1], REG[2])]
    don = {k[0]: i for i, k in enumerate(main_j, 1)}
    acc = {k[1]: i + 1 for i, k in enumerate(main_j, 1)}

    # ---- consensus sequence of the controls and translation (cell 543)
    C_all = sum(res[lib]['base'] for lib in res if not lib.startswith('P'))

    def cons(a, b):
        sub = C_all[a - REG[1]:b - REG[1] + 1]
        return ''.join(BASES[i] if s > 0 else 'N' for i, s in zip(sub.argmax(1), sub.sum(1)))
    exons = ex[:-1] + [(135168545, 135168749)]
    mrna = ''
    gmap = []
    for a, b in exons:
        mrna += cons(a, b)
        gmap += list(range(a, b + 1))
    st = gmap.index(C68) - 67
    cds = mrna[st:]
    prot = tr(cds)
    stop = prot.find('*')
    stop_g = gmap[st + stop * 3]
    stop_exon = next(i for i, (a, b) in enumerate(exons, 1) if a <= stop_g <= b)
    Lx = {i: b - a + 1 for i, (a, b) in enumerate(exons, 1)}
    del_nt = sum(Lx[i] for i in range(11, 17))
    cds_del = ''.join(cons(a, b) for i, (a, b) in enumerate(exons, 1) if not 11 <= i <= 16)
    gm_del = [p for i, (a, b) in enumerate(exons, 1) if not 11 <= i <= 16 for p in range(a, b + 1)]
    st2 = gm_del.index(C68) - 67
    pd_ = tr(cds_del[st2:])
    s2 = pd_.find('*')
    stop2_exon = next(i for i, (a, b) in enumerate(exons, 1) if a <= gm_del[st2 + s2 * 3] <= b)
    new_aa = pd_[(sum(Lx[i] for i in range(1, 11)) - st) // 3: s2]

    # ---- RefSeq exon numbers (cells 544-545)
    ex_ref, seq = refseq_exons(args.no_refseq)
    refnum = {}
    if ex_ref:
        for i in range(2, 23):
            a, b = exons[i - 1]
            s_ = cons(a, b)
            k = seq.find(s_[5:-5])
            refnum[i] = next((n for n, (x, y) in enumerate(ex_ref, 1) if x <= k + 6 <= y), None)
    ref_status = 'NCBI NM_012233.3' if ex_ref else 'assumed (consensus + 1, as found in cell 545)'
    ex_tab = pd.DataFrame([{'consensus_exon': i, 'start': a, 'end': b, 'length': b - a + 1,
                            'RefSeq_exon': refnum.get(i, i + 1) if ex_ref else i + 1,
                            'RefSeq_exon_source': ref_status if (not ex_ref or i in refnum) else 'not mapped',
                            'maternal_deletion': 11 <= i <= 16}
                           for i, (a, b) in enumerate(exons, 1)])
    if ex_ref:   # first / last exon were not searched in cell 545
        ex_tab.loc[~ex_tab.consensus_exon.isin(refnum), 'RefSeq_exon'] = np.nan

    jrows = []
    for k, v in sorted(J.items()):
        jrows.append({'donor_last_exonic_base': k[0], 'acceptor_first_exonic_base': k[1],
                      'intron_length': k[1] - k[0] - 1, 'main_chain': k in main_j,
                      'donor_consensus_exon': don.get(k[0]), 'acceptor_consensus_exon': acc.get(k[1]),
                      'total': v, **{lib: res[lib]['junc'][k] for lib in LIBS}})
    jt = pd.DataFrame(jrows)
    for c_ in ['donor_consensus_exon', 'acceptor_consensus_exon']:
        jt[c_] = jt[c_].astype('Int64')

    pc = pd.DataFrame([
        ('n main junctions (total >= 50 reads, 9 libraries)', len(main_j)),
        ('n consensus exons', len(exons)),
        ('c.1 genomic (chr2)', gmap[st]),
        ('start codon (control consensus)', cds[:3]),
        ('codon 23 (reference, controls)', cds[66:69]),
        ('protein length (aa, to first stop)', stop if stop >= 0 else
         'no in-frame stop within the 23 consensus exons (prot.find returned -1)'),
        ('N in CDS', cds[:stop * 3].count('N')),
        ('stop codon genomic (chr2)', stop_g if stop >= 0 else 'n/a'),
        ('exon of stop (consensus numbering)', stop_exon if stop >= 0 else 'n/a'),
        ('deleted consensus exons 11-16 (= RefSeq 12-17), nt', del_nt),
        ('deleted nt modulo 3', del_nt % 3),
        ('protein length after deletion (aa)', s2),
        ('exon of new stop after deletion (consensus numbering)', stop2_exon),
        ('new aa after the exon 11/17 junction', new_aa),
        ('RefSeq exon numbering', ref_status),
    ], columns=['item', 'value'])
    pc['value'] = pc['value'].astype(str)

    RES.mkdir(parents=True, exist_ok=True)
    fx = RES / "rab3gap1_bam_summary.xlsx"
    with pd.ExcelWriter(fx) as w:
        c68.to_excel(w, sheet_name='c68_allele', index=False)
        libs.to_excel(w, sheet_name='libraries', index=False)
        ex_tab.to_excel(w, sheet_name='exons', index=False)
        jt.to_excel(w, sheet_name='junctions', index=False)
        pc.to_excel(w, sheet_name='protein_consequence', index=False)
    depth = pd.DataFrame({lib: res[lib]['base'].sum(1) for lib in LIBS}, index=pd.Index(pos, name='position_chr2'))
    depth = depth[(depth > 0).any(axis=1)]
    fd = RES / "rab3gap1_depth_per_base.csv.gz"
    depth.to_csv(fd)

    pd.set_option('display.width', 200)
    print(c68[['library', 'group', 'library_ids_in_header', 'A', 'C', 'G', 'T', 'depth', 'paternal_A_pct',
               'mpileup_like_depth', 'mpileup_like_paternal_A_pct']].round(1).to_string(index=False))
    print(pc.to_string(index=False))
    print('wrote', fx, 'and', fd, f'({len(depth)} positions)')


if __name__ == '__main__':
    main()
