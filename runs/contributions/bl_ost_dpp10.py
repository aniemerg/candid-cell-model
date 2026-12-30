"""Human DPP10 (Q8N608) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 22387313.
Select one site within the terminal 50 residues.
Only this site is tracked among 6 reported site(s).
Assume membrane insertion without a separate signal cleavage.
Assume only late OST-B access at this site.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000175497, hepatocytes 0.8 nCPM.
Assume a mean wait of 796/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "DPP10", cleavable=False, baseline=0.8 * U / 1_000_000,
    completion=(400 / 796) / T, capture=1 / (U * T), release=0.5 / T,
    transition=0 / T, escape=1 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
