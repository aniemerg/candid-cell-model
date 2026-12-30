"""Human C1GALT1C1 (Q96EU7) uses a shared ER glycan and glucose trimming.

Cherepanova et al., PMID 31296534, Table S1, HEK293 glycoproteins.
Select one site within the terminal 50 residues.
Only this site is tracked among 1 reported site(s).
Assume membrane insertion without a separate signal cleavage.
Assume only late OST-B access at this site.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000171155, hepatocytes 0.5 nCPM.
Assume a mean wait of 318/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "C1GALT1C1", cleavable=False, baseline=0.5 * U / 1_000_000,
    completion=(400 / 318) / T, capture=1 / (U * T), release=0.5 / T,
    transition=0 / T, escape=1 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
