"""Human AMY2A (P04746) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 10091666, 10769135, 11772019.
Select one site within the terminal 50 residues.
Only this site is tracked among 1 reported site(s).
Assume a cleaved signal.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000243480, hepatocytes 0 nCPM. A reported zero sets only this scenario.
Assume a mean wait of 511/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "AMY2A", cleavable=True, baseline=0 * U / 1_000_000,
    completion=(400 / 511) / T, capture=1 / (U * T), release=0.5 / T,
    transition=1 / T, escape=0.25 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
