"""Human GOLM1 (Q8NBJ4) uses a shared ER glycan and glucose trimming.

Cherepanova et al., PMID 31296534, Table S1, HEK293 glycoproteins.
Select one site outside the terminal 50 residues.
Only this site is tracked among 2 reported site(s).
Assume membrane insertion without a separate signal cleavage.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000135052, hepatocytes 12.9 nCPM.
Assume a mean wait of 401/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "GOLM1", cleavable=False, baseline=12.9 * U / 1_000_000,
    completion=(400 / 401) / T, capture=1 / (U * T), release=0.5 / T,
    transition=1 / T, escape=0.5 / T, transfer=2 / (U * T),
)
parts = client.parts
start = client.start
