"""Human FAM171A1 (Q5VUB5) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 19159218, 30312582.
Cherepanova et al., PMID 31296534, Table S1, HEK293 glycoproteins.
Select one site outside the terminal 50 residues.
Only this site is tracked among 2 reported site(s).
Assume a cleaved signal.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000148468, hepatocytes 41.1 nCPM.
Assume a mean wait of 890/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "FAM171A1", cleavable=True, baseline=41.1 * U / 1_000_000,
    completion=(400 / 890) / T, capture=1 / (U * T), release=0.25 / T,
    transition=0.5 / T, escape=0.25 / T, transfer=1 / (U * T),
)
parts = client.parts
start = client.start
