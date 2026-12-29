"""R-HSA-5251557. The AMER1 gene is transcribed and translated into mobile AMER1.

PMID 17510365 (Major et al. 2007, Science, abstract read): WTX, that is
AMER1, binds beta-catenin and the destruction complex and promotes
beta-catenin ubiquitination and degradation. PMID 17204608 (Rivera et al.
2007, Science, abstract read): the X-linked gene is inactivated in Wilms
tumor, so the cell's phenotype tracks how much AMER1 protein there is.
Neither paper, and no Reactome annotation, reports an AMER1 promoter
element, a transcription factor at it or any rate.

What this module changes. `mobile_amer1` is declared in l06_amer1 with its
sharing policy, and it is drawn on there for Wnt-driven AXIN recruitment at
PI(4,5)P2, by l09_amer1_membrane for the membrane AXIN hold, and by
l10_keap1_etge for KEAP1 occupancy. It had no supply and no loss of any
kind: the pool was pinned at its start of zero, so AMER1 was effectively
absent rather than unknown. This module owns both, and declares no new
protein pool.

Which promoter and transcript. One AMER1 promoter, present and open: no
repressor is characterized for it, so none is invented. Transcription is the
shared route the other genes in this cell use, so the single-exon AMER1
transcript takes its share of the polymerase completion against the ACTB and
ALDH2 load of runs.contributions.transcription and the accessible fraction
of runs.accessibility, and the message then competes for the shared
ribosomes of runs.contributions.translation. That is the regulated part
here: AMER1 output responds to chromatin state and transcriptional load,
which are existing cell state, not to a factor this evidence does not name.

How the output feeds a process already in this cell. More mobile AMER1
raises three things that currently see an empty pool: the AMER1:AXIN:WNT3A
:LRP6 recruitment of l06_amer1, which consumes AXIN and so competes with
the APC-AXIN destruction complex of l12_apc_axin for the same scaffold; the
membrane AXIN hold of l09_amer1_membrane; and the ETGE-motif occupancy of
KEAP1 in l10_keap1_etge, which takes KEAP1 away from NRF2. The transcript
itself also debits the shared polymerase share and ribosomes, so every other
message in the cell sees a little less of both.

Measured, borrowed and assumed. Measured: the protein is 1135 aa, about
135 kDa (UniProt Q5JTC6). Borrowed: the l04_mnt completion share and its
message decay, the l04_cebpa mass convention of 35.9 kDa at 1/T for the
ribosome dwell, and a 0.1/T first-order protein loss, the 10 T lifetime used
for the other scaffolds in this cohort. Assumed and replaceable: one lumped
promoter at 0.001 U with no sequence, no position and no repressor; no
regulated induction; and loss only from the mobile form, the complexes being
protected, as l06_amer1 assumes for its intermediates. The promoter amount
and the borrowed share together absorb promoter strength, message yield and
copy number, none of which is measured here.

This does change the default cell: mobile AMER1 rises from zero to a small
steady level set by the borrowed share against the 0.1/T loss, where before
it was fixed at zero. That is the intended correction, since zero was
standing in for an unmeasured amount. The `--sc01` scenario is untouched.
Compare mobile AMER1, free AXIN, the APC-AXIN degron route and free KEAP1
with the promoter at 0.001 U and at zero. Implemented, not executed.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l06_amer1 import free as amer1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Amer1Template(MNTTemplate):
    source = (
        "No AMER1 promoter element or factor is reported in PMID 17510365 "
        "or 17204608. Borrow the l04_mnt completion share per available "
        "promoter and its message decay, with one open promoter per cell."
    )


promoter = cell.stock(nucleus, "available_amer1_promoter", U)
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "amer1_mrna", "amer1_inactive_mrna", "amer1_ribosomes"))
# Mobile AMER1 keeps its declaration, start and sharing policy in l06_amer1;
# this module owns its supply and its first-order loss, which had no owner.
parts: tuple[Component, ...] = (
    Amer1Template(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=promoter, message=message).named("l09_amer1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_amer1_message_decay"),
    # 1135 aa, about 135 kDa (UniProt Q5JTC6), on the 35.9 kDa at 1/T mass
    # convention of l04_cebpa.
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=amer1,
                   turnover=(35.9 / 135) / T).named("l09_amer1_translation"),
    degradation(amer1, 0.1 / T,
                source="Assume a 10 T mobile lifetime, as for the other scaffolds in this "
                       "cohort; no AMER1 half-life is reported. Complexes are protected."),
)
# The promoter is genomic, present and open; no repressor is characterized.
start: dict[Stock, Quantity] = {promoter: 0.001 * U, message: 0 * U,
                                inactive: 0 * U, engaged: 0 * U}
