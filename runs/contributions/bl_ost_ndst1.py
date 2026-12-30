"""Human NDST1 (P52848) uses a shared ER glycan and glucose trimming.

Cherepanova et al., PMID 31296534, Table S1, HEK293 glycoproteins.
Select one site outside the terminal 50 residues.
Only this site is tracked among 1 reported site(s).
Assume membrane insertion without a separate signal cleavage.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000070614, hepatocytes 78.5 nCPM.
Assume a mean wait of 882/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "NDST1", cleavable=False, baseline=78.5 * U / 1_000_000,
    completion=(400 / 882) / T, capture=1 / (U * T), release=1 / T,
    transition=1 / T, escape=1 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
