"""Human SERPINA4 (P29622) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 12754519, 16335952, 42282852.
Select one site outside the terminal 50 residues.
Only this site is tracked among 3 reported site(s).
Assume a cleaved signal.
Assume only late OST-B access at this site.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000100665, hepatocytes 9.7 nCPM.
Assume a mean wait of 427/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "SERPINA4", cleavable=True, baseline=9.7 * U / 1_000_000,
    completion=(400 / 427) / T, capture=1 / (U * T), release=1 / T,
    transition=0 / T, escape=1 / T, transfer=2 / (U * T),
)
parts = client.parts
start = client.start
