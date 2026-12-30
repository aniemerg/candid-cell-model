"""Human SEMA4B (Q9NPR2) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 16335952.
Select one site outside the terminal 50 residues.
Only this site is tracked among 2 reported site(s).
Assume a cleaved signal.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000185033, hepatocytes 26.1 nCPM.
Assume a mean wait of 837/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "SEMA4B", cleavable=True, baseline=26.1 * U / 1_000_000,
    completion=(400 / 837) / T, capture=1 / (U * T), release=0.5 / T,
    transition=1 / T, escape=0.5 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
