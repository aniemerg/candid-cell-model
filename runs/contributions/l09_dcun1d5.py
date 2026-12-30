"""A supplemental SCF precursor pulse, separate from background renewal.

R03 Q9BTE7 IPI 652158–9 links DCUN1D5 to UBE2M and CUL1–RBX1.
PMID 24192928 supports promotion of cullin neddylation and nuclear
localization. Track a single additional cohort of already assembled
SKP1–CUL1–RBX1 lacking NEDD8. On activation the cores join l09_kdm2a
and can be allocated to competing F-box proteins. No duplicate synthesis.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import delivery_sources
from runs.contributions import l09_ube2m as e2
from runs.contributions.l09_kdm2a import core
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class DCNRecruitment(Component):
    source = (
        "Q9BTE7 GO:0097602 and GO:2000436. Assume rapid nucleocytoplasmic "
        "access to the common pool of loaded, N-terminally acetylated UBE2M. "
        "No stable E2 retention. Assume 1 T recruitment and release, "
        "1/(U T) assisted transfer as for CUL3 and one quarter that rate "
        "for basal RBX1 transfer. The enhancement is illustrative."
    )
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    unbinding = parameter(1 / T, nonnegative=True)
    assisted = parameter(1 / (U * T), nonnegative=True)
    basal = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(
        rate=binding * inactive * factor,
        per_cycle=[spend(1, inactive), spend(1, factor), form(1, recruited)],
    )
    dissociate = cycle(
        rate=unbinding * recruited,
        per_cycle=[spend(1, recruited), form(1, inactive), form(1, factor)],
    )
    transfer = cycle(
        rate=assisted * recruited * loaded,
        per_cycle=[spend(1, recruited), spend(1, loaded), form(1, active),
                   form(1, factor), form(1, free)],
        publish_extent=True,
    )
    bypass = cycle(
        rate=basal * inactive * loaded,
        per_cycle=[spend(1, inactive), spend(1, loaded), form(1, active), form(1, free)],
        publish_extent=True,
    )


inactive = cell.stock(nucleus, "unneddylated_scf_core", U)
factor = cell.stock(nucleus, "available_dcun1d5", U)
recruited = cell.stock(nucleus, "dcun1d5_scf_core", U)
recruitment = DCNRecruitment(inactive=inactive, active=core, factor=factor, recruited=recruited,
                             loaded=e2.loaded, free=e2.free)
parts: tuple[Component, ...] = (
    recruitment, Access(pool=inactive).named("unneddylated_scf_access"),
    Access(pool=factor).named("dcun1d5_access"), Access(pool=recruited).named("dcun1d5_scf_access"),
    synthesis(factor, 0.1 * U / T, source="Assume replacement at 1 U idle factor."),
    degradation(factor, 0.1 / T, source="Assume free lifetime 10 T. Bound factor protected."),
)
# Precursor remaining plus both transfer extents traces the added cohort,
# including recruited precursor and excluding pre-existing competent cores.
start: dict[Stock, Quantity] = {inactive: 0 * U, factor: 1 * U, recruited: 0 * U}


# Human DCUN1D5 (UniProtKB Q9BTE7, GO:0005634 nucleus, IDA, PMID 18445686) supplies
# DCNRecruitment.
# DCUN1D5 is a nuclear cullin-binding factor that promotes neddylation. Consider its
# availability to assist recruitment of UBE2M to CUL1-RBX1. PMID 18445686 and 24192928,
# UniProtKB Q9BTE7.
# Supply the free cofactor before CUL1 engagement. No new NEDD8 is implied. Apply one folding
# step before effective nuclear entry.
# Human Protein Atlas hepatocytes, ENSG00000137692, 39.5 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 237/400 T from the UniProt chain length. Select DCUN1D5 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "DCUN1D5", factor, location="nucleus", route="fold_entry",
    resident=True, residues=237, ncpm=39.5, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)
