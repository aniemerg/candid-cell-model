"""Human OIT3 (Q8WWZ8) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 19159218.
Select one site outside the terminal 50 residues.
Only this site is tracked among 1 reported site(s).
Assume a cleaved signal.
Assume only late OST-B access at this site.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000138315, hepatocytes 1.5 nCPM.
Assume a mean wait of 545/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "OIT3", cleavable=True, baseline=1.5 * U / 1_000_000,
    completion=(400 / 545) / T, capture=1 / (U * T), release=1 / T,
    transition=0 / T, escape=1 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
