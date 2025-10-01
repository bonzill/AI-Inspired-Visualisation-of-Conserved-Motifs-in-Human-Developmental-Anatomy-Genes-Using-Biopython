#!/usr/bin/env python3
"""run_real_fetch_and_analysis.py

Fetches real protein sequences for specified genes and species from NCBI using Biopython Entrez,
performs simple alignment/analysis, and creates visualizations similar to the simulated pipeline.

USAGE:
 - Edit the GENE_LIST and SPECIES_LIST as needed.
 - Set your email and (optionally) NCBI API key in the ENTREZ settings below.
 - Install dependencies (see conda_setup.txt) and ensure 'muscle' or 'clustalw2' is available if you want external alignment.
 - Run: python run_real_fetch_and_analysis.py

Notes:
 - This script does NOT perform GPU work and is lightweight.
 - The script fetches protein sequences by gene name using NCBI's Entrez 'gene' and 'protein' databases.
 - For reproducible runs, set Entrez.email and Entrez.api_key.
"""

from Bio import Entrez, SeqIO
import time, sys, os
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from sklearn.tree import DecisionTreeClassifier, export_text
import pandas as pd

# --- CONFIGURE ---
ENTREZ_EMAIL = 'bonifacesalifu@gmail.com'  # <- set your email here
ENTREZ_API_KEY = None  # <- optional: set your NCBI API key here if you have one (faster/rate limits)
OUTDIR = Path('real_biopython_analysis_outputs')
OUTDIR.mkdir(parents=True, exist_ok=True)

# Genes and species to fetch (human, mouse, zebrafish)
GENE_LIST = ['HOXA1', 'SHH', 'BMP4']
SPECIES_LIST = ['Homo sapiens', 'Mus musculus', 'Danio rerio']

# Configure Entrez
Entrez.email = ENTREZ_EMAIL
if ENTREZ_API_KEY:
    Entrez.api_key = ENTREZ_API_KEY

def fetch_protein_accessions(gene_name, species):
    query = f"{gene_name}[Gene Name] AND {species}[Organism]"
    handle = Entrez.esearch(db='gene', term=query, retmax=20)
    rec = Entrez.read(handle)
    handle.close()
    ids = rec.get('IdList', [])
    accessions = []
    for gid in ids:
        link = Entrez.elink(dbfrom='gene', id=gid, linkname='gene_protein')
        linkrec = Entrez.read(link)
        link.close()
        for lr in linkrec:
            if 'LinkSetDb' in lr:
                for ldb in lr['LinkSetDb']:
                    if ldb.get('DbTo')=='protein':
                        for item in ldb.get('Link'):
                            accessions.append(item['Id'])
    return accessions

def fetch_protein_sequence_by_uid(uid):
    handle = Entrez.efetch(db='protein', id=str(uid), rettype='fasta', retmode='text')
    recs = list(SeqIO.parse(handle, 'fasta'))
    handle.close()
    return recs

def main():
    all_records = []
    for gene in GENE_LIST:
        for sp in SPECIES_LIST:
            print('Fetching for', gene, sp)
            accs = fetch_protein_accessions(gene, sp)
            if not accs:
                print(f'  No protein accessions found for {gene} in {sp}')
                continue
            recs = fetch_protein_sequence_by_uid(accs[0])
            if recs:
                rec = recs[0]
                rec.id = f"{sp.split()[0]}_{gene}"
                rec.description = f"Fetched {gene} from {sp}"
                all_records.append(rec)
            time.sleep(0.4)
    fasta_path = OUTDIR / 'fetched_sequences.fasta'
    SeqIO.write(all_records, str(fasta_path), 'fasta')
    print('Saved sequences to', fasta_path)
    seqs = [str(r.seq) for r in all_records]
    ids = [r.id for r in all_records]
    if len(seqs) < 2:
        print('Not enough sequences retrieved for analysis. Exiting.')
        return
    L = min(len(s) for s in seqs)
    aln = np.array([[c for c in s[:L]] for s in seqs])
    cons = []
    for i in range(L):
        col = aln[:,i]
        vals, counts = np.unique(col, return_counts=True)
        cons.append(counts.max()/len(col))
    import pandas as pd
    pd.DataFrame({'position': list(range(1,L+1)), 'conservation': cons}).to_csv(OUTDIR/'conservation_by_position.csv', index=False)
    import matplotlib.pyplot as plt
    plt.figure(figsize=(10,3))
    plt.plot(range(1,L+1), cons)
    plt.xlabel('Position')
    plt.ylabel('Conservation')
    plt.title('Per-position conservation (fetched sequences)')
    plt.tight_layout()
    plt.savefig(OUTDIR/'conservation_plot_fetched.png', dpi=150)
    print('Wrote conservation plot.')
    print('Done. Inspect files in', OUTDIR)

if __name__ == '__main__':
    main()