"""Human PRADC1 (Q9BSG0) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 15498570.
Select one site within the terminal 50 residues.
Only this site is tracked among 1 reported site(s).
Assume a cleaved signal.
Assume only late OST-B access at this site.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000135617, hepatocytes 74.1 nCPM.
Assume a mean wait of 188/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "PRADC1", cleavable=True, baseline=74.1 * U / 1_000_000,
    completion=(400 / 188) / T, capture=1 / (U * T), release=0.5 / T,
    transition=0 / T, escape=0.5 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
