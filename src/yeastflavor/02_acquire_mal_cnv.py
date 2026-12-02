# %%
# 2. Maltose / maltotriose transporter copy number in complete genomes
import os, io, re, time
import pandas as pd

EMAIL, TOOL = os.environ.get('NCBI_EMAIL', 'anonymous@example.org'), 'bch339n_project'
# file names into the new cnv folder
CNV = 'data/cnv'
STRAINS_CSV = f'{CNV}/complete_genome_strains.csv'
HITS_TSV = f'{CNV}/mal_blast_hits.tsv'
COPY_CSV = f'{CNV}/mal_copy_number.csv'
QFASTA = f'{CNV}/mal_query_cds.fasta'
GENES = {  # S288C CDS: chromosome record, start, stop, strand (1 = +, 2 = -)
    'MAL11': ('NC_001139.9', 1073963, 1075813, 2),
    'MAL31': ('NC_001134.8', 802631, 804475, 2),
    'MPH2':  ('NC_001136.10', 5985, 7814, 1),
    'MPH3':  ('NC_001142.9', 738008, 739816, 2)}
os.makedirs(CNV, exist_ok=True)

# %%
# efetching FASTA files for each MAL + MPH gene of interest using reference info above (cached)
if not os.path.exists(QFASTA):
    from Bio import Entrez
    Entrez.email, Entrez.tool = EMAIL, TOOL
    with open(QFASTA, 'w') as out:
        for g, (acc, s, e, strand) in GENES.items():
            fa = Entrez.efetch(db='nuccore', id=acc, rettype='fasta', retmode='text',
                               seq_start=s, seq_stop=e, strand=strand).read()
            out.write(f'>{g}_S288C {acc}:{s}-{e}\n' + ''.join(fa.split('\n')[1:]).strip() + '\n')
            time.sleep(0.4)
from Bio import SeqIO
QUERIES = {r.id.split('_')[0]: str(r.seq) for r in SeqIO.parse(QFASTA, 'fasta')}

# print length of reference sequence for each gene of interest
QLEN = {g: len(s) for g, s in QUERIES.items()}
print(QLEN)

# %%
# Strain set: chromosome-level assemblies -> nuccore records (Entrez esearch / esummary / elink)
from http.client import IncompleteRead

# function to get NCBI assembly summaries in batches of 100
def safe_esummary_assembly(id_list, batch_size=100):
    all_docs = []
    for i in range(0, len(id_list), batch_size):
        batch = id_list[i:i + batch_size]
        for attempt in range(3):
            try:
                h = Entrez.esummary(db='assembly', id=','.join(batch), report='full')
                res = Entrez.read(h)
                h.close()
                all_docs.extend(res['DocumentSummarySet']['DocumentSummary'])
                time.sleep(0.4)
                break
            except IncompleteRead:
                if attempt == 2:
                    raise
                time.sleep(2)
    return all_docs

if not os.path.exists(STRAINS_CSV):
    from Bio import Entrez
    Entrez.email, Entrez.tool = EMAIL, TOOL
    term = ('(txid4932[orgn] OR txid27292[orgn]) AND ("complete genome"[filter] OR '
            '"chromosome level"[filter]) AND latest[filter]')
    # NCBI query to find IDs matching the search term above
    ids = Entrez.read(Entrez.esearch(db='assembly', term=term, retmax=1000))['IdList']
    # get metadata summaries for each returned ID (in batches of 100, retrying dropped connections)
    summaries = safe_esummary_assembly(ids)

    # function to help identify use of a strain
    def infer_group(text, strain_name):
        t = (text + ' ' + strain_name).lower()
        if 's288c' in t or 'w303' in t or 'cen.pk' in t or 'sigma1278b' in t or 'sk1' in t or 'laboratory' in t:
            return 'Laboratory'
        if 'pastorianus' in t or 'carlsbergensis' in t or 'lager' in t or 'bottom ferment' in t:
            return 'Lager'
        if 'jean-talon' in t or 'ale' in t or 'top ferment' in t or 'beer' in t or 'brewing' in t:
            return 'Ale'
        if 'wine' in t or 'vineyard' in t or 'grape' in t or 'must' in t:
            return 'Wine'
        if 'sake' in t or 'kyokai' in t:
            return 'Sake'
        if 'shochu' in t or 'awamori' in t:
            return 'Shochu/Awamori'
        if 'spirit' in t or 'whisky' in t or 'distill' in t or 'rum' in t:
            return 'Spirits'
        if 'bioethanol' in t or 'ethanol' in t or 'fuel' in t:
            return 'Bioethanol'
        if 'bak' in t or 'bread' in t or 'dough' in t:
            return 'Baking'
        if 'clinical' in t or 'patient' in t or 'blood' in t or 'human' in t:
            return 'Clinical'
        if 'wild' in t or 'forest' in t or 'oak' in t or 'soil' in t or 'bark' in t or 'nature' in t:
            return 'Wild'
        return 'Other/Unknown'

    # any summary with one of these strain names must be kept
    MUST_KEEP = {'S288C', 'CBS 1483', 'CBS 1513', 'Jean-Talon'}
    candidates = []
    for doc in summaries:
        infra = doc.get('Biosource', {}).get('InfraspeciesList', [])
        # strain name
        st_name = infra[0].get('Sub_value', '') if infra else doc.get('AssemblyName', '')
        # N50 length is a measure of continuity: is the sequence made from many broken pieces or longer continuous pieces
        n50 = int(doc.get('ContigN50', 0))
        # is it the reference S288C sequence or one of the must-keep strains
        is_ref_s288c = doc.get('AssemblyAccession', '').startswith('GCF_000146045') or 'R64' in doc.get('AssemblyName', '')
        is_must = is_ref_s288c or any(k.lower() in st_name.lower() for k in MUST_KEEP)
        # keep if N50 length is good (long-read assemblies) or the strain is a must-keep
        if n50 >= 400000 or is_must:
            # give strains priority
            priority = 0 if is_ref_s288c else (1 if is_must else 2)
            # add summary (priority, uid, description, strain name, and if S288C or not)
            candidates.append((priority, doc.attributes['uid'], doc, st_name, is_ref_s288c))

    # sort strains in candidates by priority
    candidates.sort(key=lambda x: x[0])
    # time to narrow down candidates to a few selected strains
    selected = []
    seen_strains = set()
    for priority, uid, doc, st_name, is_ref_s288c in candidates:
        # keep the strain name of S288C, and clean up strain name of others
        clean_st = 'S288C' if is_ref_s288c else st_name.strip()
        if not clean_st or clean_st in seen_strains:
            continue
        seen_strains.add(clean_st)
        selected.append((uid, doc, clean_st))
        # keeping 36 strain summaries to keep runtime not so long
        if len(selected) >= 36:
            break

    # search for chromosome accession numbers for each of the selected strains
    rows = []
    for uid, doc, clean_st in selected:
        nuc_ids = []
        # RefSeq as first search and GenBank as second search
        for linkname in ('assembly_nuccore_refseq', 'assembly_nuccore_insdc'):
            link = Entrez.read(Entrez.elink(dbfrom='assembly', db='nuccore', id=uid, linkname=linkname))
            if link and link[0].get('LinkSetDb'):
                nuc_ids = [l['Id'] for ls in link[0]['LinkSetDb'] for l in ls.get('Link', [])]
                # if RefSeq worked, nuc_ids exists, so break to skip GenBank search
                if nuc_ids:
                    break
        # if there are no DNA records of this strain, skip it
        if not nuc_ids:
            continue
        # get text summary, then find accession number from summary, skipping mitochondrial DNA
        nuc_summ = Entrez.read(Entrez.esummary(db='nuccore', id=','.join(nuc_ids)))
        chr_accs = [d['AccessionVersion'] for d in nuc_summ if 'mitochondri' not in d['Title'].lower()]
        if not chr_accs:
            continue
        # assign species, find org that submitted data, and infer the strain use using infer_group
        sp = 'S. pastorianus' if 'pastorianus' in doc.get('SpeciesName', '').lower() else 'S. cerevisiae'
        niche = doc.get('SubmitterOrganization', '')
        grp = infer_group(f"{doc.get('AssemblyName', '')} {niche} {doc.get('SpeciesName', '')}", clean_st)
        # add info for each strain to rows, with each chromosome ID separated by ;
        rows.append({
            'strain': clean_st,
            'assembly_accession': doc.get('AssemblyAccession', ''),
            'group': grp,
            'species': sp,
            'source_niche': niche,
            'nuccore_accessions': ';'.join(chr_accs)
        })
        time.sleep(0.35)

    # shortcut: keyword groups are rough; the cached table in data/cnv was checked by hand, so re-check groups after a fresh run
    pd.DataFrame(rows).to_csv(STRAINS_CSV, index=False)
strains = pd.read_csv(STRAINS_CSV)
acc2strain = {a: row.strain for row in strains.itertuples() for a in row.nuccore_accessions.split(';')}
# confirm all 36 strains, and how many are in each group
print(len(strains), 'assemblies;', strains.group.value_counts().to_dict())

# %%
# BLAST each assembly (records packed into <= 9.5 Mb batches: the bl2seq subject limit is 10 Mb)
# function to align genes of interest to a list of chromosome accession numbers
def blast2seq(query_fasta, subject_accs):
    import requests
    # defines search parameters and creates request ID
    url = 'https://blast.ncbi.nlm.nih.gov/'
    put = requests.post(url + 'BlastAlign.cgi', data=dict(
        CMD='Put', PROGRAM='blastn', MEGABLAST='on', BLAST_SPEC='blast2seq', QUERY=query_fasta,
        SUBJECTS='\n'.join(subject_accs), EXPECT='1e-50', HITLIST_SIZE=500, EMAIL=EMAIL, TOOL=TOOL)).text
    rid = re.search(r'name="RID" value="(\w+)"', put).group(1)
    while True:
        time.sleep(15)
        # use request ID to check the job status
        info = requests.get(url + 'Blast.cgi', params=dict(CMD='Get', FORMAT_OBJECT='SearchInfo', RID=rid)).text
        if 'Status=READY' in info: break
        if 'Status=WAITING' not in info: raise RuntimeError(rid + ' failed')
    # return text in BLAST tabular format and filter out comment/header lines (start with #)
    txt = requests.get(url + 'Blast.cgi', params=dict(CMD='Get', FORMAT_TYPE='Text', ALIGNMENT_VIEW='Tabular',
                                                      DESCRIPTIONS=5000, ALIGNMENTS=5000, RID=rid)).text
    return [l.split('\t') for l in txt.splitlines() if re.match(r'^\S+\t', l) and not l.startswith('#')]

if not os.path.exists(HITS_TSV):
    from Bio import Entrez
    Entrez.email, Entrez.tool = EMAIL, TOOL
    # join reference genes into one FASTA query string
    qfa = ''.join(f'>{g}\n{s}\n' for g, s in QUERIES.items())
    rows = []
    for row in strains.itertuples():
        # make chromosome accession numbers into list
        accs = row.nuccore_accessions.split(';')
        # get nuccore summary, then find size of chromosome and title
        summ = Entrez.read(Entrez.esummary(db='nuccore', id=','.join(accs)))
        size = {d['AccessionVersion']: int(d['Length']) for d in summ}
        title = {d['AccessionVersion']: d['Title'] for d in summ}
        # make chromosomes into batches of 9.5 Mb so NCBI's blast2seq limit isn't exceeded
        batches = []
        for a in sorted(accs, key=size.get, reverse=True):          # first-fit packing
            b = next((b for b in batches if b[0] + size[a] <= 9.5e6), None)
            if b is None: b = [0, []]; batches.append(b)
            b[0] += size[a]; b[1].append(a)
        # blast2seq for each gene in each chromosome
        for _, batch in batches:
            for h in blast2seq(qfa, batch):
                rows.append(h[:12] + [title.get(h[1], '')])
            time.sleep(10)

    # make DataFrame with BLAST info for high-scoring pairs (HSPs)
    cols = 'gene sacc pident length mismatch gapopen qstart qend sstart send evalue bitscore title'.split()
    hits = pd.DataFrame(rows, columns=cols)
    # make sure all columns except gene name and sacc are numeric
    for c in cols[2:12]: hits[c] = pd.to_numeric(hits[c])
    # query coverage = aligned query length divided by reference gene length
    hits['qcov'] = (hits.qend - hits.qstart + 1) / hits.gene.map(QLEN)
    # match strain accession to strain name
    hits['strain'] = hits.sacc.map(acc2strain)
    hits[['gene', 'sacc', 'pident', 'length', 'qcov', 'sstart', 'send', 'qstart', 'qend', 'evalue',
          'bitscore', 'strain', 'title']].to_csv(HITS_TSV, sep='\t', index=False)
hits = pd.read_csv(HITS_TSV, sep='\t')
print(len(hits), 'HSPs (all, unfiltered)')

# %%
# Filter, then count copies: raw HSP counts and best-query assignment of merged loci
# filter and count best hits for genes of interest, 80% sequence identity and 70% of length
keep = hits[(hits.pident >= 80) & (hits.length >= 0.7 * hits.gene.map(QLEN))].copy()
# smallest chromosome coordinate is lo, larger coordinate is hi
keep['lo'] = keep[['sstart', 'send']].min(axis=1)
keep['hi'] = keep[['sstart', 'send']].max(axis=1)

# Score = bitscore / query length: raw bitscore favours the longer MPH2 query even at the MPH3 locus
# (MPH2 and MPH3 are 99.9% identical), so we normalise by the query's maximum possible length.
# normalize bitscores by dividing by gene total length
keep['score'] = keep.bitscore / keep.gene.map(QLEN)

def best_loci(df):
    """Greedy: best-scoring HSP first; an HSP overlapping an existing locus by >50% of the shorter joins it."""
    loci = []
    # sort hits by score
    for h in df.sort_values('score', ascending=False).itertuples():
        for L in loci:
            # if h overlaps any genes already saved in that chromosome, then don't save it
            if L['sacc'] == h.sacc and min(L['hi'], h.hi) - max(L['lo'], h.lo) > 0.5 * min(L['hi'] - L['lo'], h.hi - h.lo):
                break
        else:
            # otherwise, save it
            loci.append(dict(sacc=h.sacc, lo=h.lo, hi=h.hi, gene=h.gene, strain=h.strain))
    return pd.DataFrame(loci)

loci = best_loci(keep)
# MPH2/MPH3 differ at a handful of sites, so sequence cannot tell them apart outside S288C;
# name them by synteny instead: chr IV-left copy = MPH2, chr X-right copy = MPH3 (S288C positions).
title = keep.drop_duplicates('sacc').set_index('sacc').title
chrom = loci.sacc.map(title).str.extract(r'chromosome (?:S[ce])?(IV|X|4|10)\b', expand=False)
mph = loci.gene.isin(['MPH2', 'MPH3'])
loci.loc[mph & chrom.isin(['IV', '4']), 'gene'] = 'MPH2'
loci.loc[mph & chrom.isin(['X', '10']), 'gene'] = 'MPH3'
# count BLAST hits per gene of interest in total, then by loci to exclude duplicates
raw = keep.groupby(['strain', 'gene']).size().unstack(fill_value=0)
best = loci.groupby(['strain', 'gene']).size().unstack(fill_value=0)
genes = list(GENES)
# strains df from earlier being edited
cn = (strains[['strain', 'assembly_accession', 'group', 'species', 'source_niche']]
      .rename(columns={'assembly_accession': 'assembly_or_record_set'}).set_index('strain'))
# filling new cn df with raw hits and best hits by strain
for g in genes:
    cn[g] = best.get(g, pd.Series(dtype=int)).reindex(cn.index).fillna(0).astype(int)   # best = main count
    cn[g + '_raw'] = raw.get(g, pd.Series(dtype=int)).reindex(cn.index).fillna(0).astype(int)
# MPH2 vs MPH3 difference is near-arbitrary, especially when genes duplicate and jump
# better to have a total count of copies of the gene
cn['MPH2_3'] = cn.MPH2 + cn.MPH3
# sum all genes to measure overall MAL transporter capacity between strains
cn['total_loci'] = cn[genes].sum(axis=1)
cn.reset_index().to_csv(COPY_CSV, index=False)

# self-checks: S288C reference has exactly one locus of each gene; best <= raw everywhere
assert cn.loc['S288C', genes].tolist() == [1, 1, 1, 1], cn.loc['S288C', genes]
assert all((cn[g] <= cn[g + '_raw']).all() for g in genes)
# print for each gene of interest, raw and best, sort by group
cn[genes + [g + '_raw' for g in genes] + ['group']].sort_values('group')
