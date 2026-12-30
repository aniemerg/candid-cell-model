"""Human SHBG (P04278) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 1400872, 16335952, 19159218, 3542030.
Select one site within the terminal 50 residues.
Only this site is tracked among 2 reported site(s).
Assume a cleaved signal.
Assume only late OST-B access at this site.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000129214, hepatocytes 16.5 nCPM.
Assume a mean wait of 402/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "SHBG", cleavable=True, baseline=16.5 * U / 1_000_000,
    completion=(400 / 402) / T, capture=1 / (U * T), release=0.5 / T,
    transition=0 / T, escape=2 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
