"""PMID 18463100 identifies the trimeric alpha4 recognition site.
PMID 30408617 supports shared gC1q recognition by alpha9beta1 in
lymphatic biology. Select human lymphatic endothelium and assume
alpha9 can bind both exposed and fibre-presented sites. Count the
explicit alpha9 tail separately from the generic alpha4 cohort.

Compare tenascin occupancy and elastic patch release at fixed
talin across alpha9 supply. Both contacts hold one alpha9beta1,
one talin and three EMILIN1 chains. Only the second also retains
the existing fibre patch. Release restores the original presentation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_emilin1 import EmilinContact, trimer
from runs.contributions.l05_itga9 import attached
from runs.contributions.l06_emilin_fibre import presented
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaNineEmilin(EmilinContact):
    source = (
        "Borrow alpha4 1/(U T) capture and 0.5/T release with "
        "one mutually exclusive integrin contact per trimer. "
        "No measured isoform or fibre affinity ratio."
    )


direct = cell.stock(cytosol, "emilin1_alpha9_beta1_talin", U)
fibre = cell.stock(cytosol, "fibre_emilin1_alpha9_beta1_talin", U)
parts: tuple[Component, ...] = (
    AlphaNineEmilin(receptor=attached, trimer=trimer, bound=direct).named("itga9_emilin1"),
    AlphaNineEmilin(receptor=attached, trimer=presented, bound=fibre).named("itga9_fibre_emilin1"),
)
start: dict[Stock, Quantity] = {direct: 0 * U, fibre: 0 * U}
