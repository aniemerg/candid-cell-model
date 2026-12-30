"""Human ITIH1 (P19827) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 19159218.
Select one site outside the terminal 50 residues.
Only this site is tracked among 1 reported site(s).
Assume a cleaved signal.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000055957, hepatocytes 1327.5 nCPM.
Assume a mean wait of 911/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "ITIH1", cleavable=True, baseline=1327.5 * U / 1_000_000,
    completion=(400 / 911) / T, capture=0.5 / (U * T), release=1 / T,
    transition=0.5 / T, escape=1 / T, transfer=2 / (U * T),
)
parts = client.parts
start = client.start
