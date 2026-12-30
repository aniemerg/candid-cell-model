"""Human TAS2R14 (Q9NYV8) uses a shared ER glycan and glucose trimming.

UniProtKB glycosylation evidence, PMID 16335952.
Select one site outside the terminal 50 residues.
Only this site is tracked among 1 reported site(s).
Assume membrane insertion without a separate signal cleavage.
Access OST-A first and OST-B after a missed window.
The window assignment is an approximation (PMIDs 31296534 and 23530066).
Binding commits one enzyme. Successful transfer consumes one donor,
returns Dol-PP and prevents a repeat transfer at the tracked site.

Human Protein Atlas, ENSG00000212127, hepatocytes 0 nCPM. A reported zero sets only this scenario.
Assume a mean wait of 317/400 T from the UniProt length.
All transition rates are assumed. Protein sorting is left downstream.
"""

from cellmodel import T, U
from runs.processing_clients import er_glycosylation

client = er_glycosylation(
    "TAS2R14", cleavable=False, baseline=0 * U / 1_000_000,
    completion=(400 / 317) / T, capture=0.5 / (U * T), release=1 / T,
    transition=1 / T, escape=1 / T, transfer=2 / (U * T),
)
parts = client.parts
start = client.start
