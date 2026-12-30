"""Human COL6A3 (P12111) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 16335952, 19159218.
Select one site outside the terminal 50 residues.
Only this site is tracked among 2 reported site(s).
Assume a cleaved signal.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000163359, hepatocytes 0.8 nCPM.
Assume a mean wait of 3177/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "COL6A3", cleavable=True, baseline=0.8 * U / 1_000_000,
    completion=(400 / 3177) / T, capture=1 / (U * T), release=1 / T,
    transition=1 / T, escape=0.5 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
