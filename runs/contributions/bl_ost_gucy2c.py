"""Human GUCY2C (P25092) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 23269669.
Select one site outside the terminal 50 residues.
Only this site is tracked among 8 reported site(s).
Assume a cleaved signal.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000070019, hepatocytes 0.7 nCPM.
Assume a mean wait of 1073/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "GUCY2C", cleavable=True, baseline=0.7 * U / 1_000_000,
    completion=(400 / 1073) / T, capture=1 / (U * T), release=0.5 / T,
    transition=0.5 / T, escape=0.25 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
