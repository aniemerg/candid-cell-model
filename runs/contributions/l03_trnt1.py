"""Reactome R-HSA-6786881, TRNT1 in the mitochondrial matrix.

Follow trimmed mt-tRNA Leu(UUR) through three ordered additions. Return
a complete end to the existing TRMT61B/LARS2 competition. Choose a
cohort unmarked at A58 without requiring universal order of modification.
Partial ends retain each C already incorporated when ATP is scarce.
One PPi is released per incorporation, two CTP and one ATP per complete
end. CTP competes directly with POLRMT downstream of SLC25A36.

CPX-26028 mitochondrial CCA-adding complex (Complex Portal human
table line 1772, ECO:0000353): TRNT1 Q96Q11 on two TRMT10C Q7L0Y3
and four HSD17B10 Q99714 with one tRNA and magnesium. The TRNT1 and
magnesium copy numbers are unresolved in that record. Human cryo-EM
PMID 38824131 and PMID 39516281 show CCA addition on the tRNA still
bound to the TRMT10C-SDR5C1 platform. Count one TRNT1 per platform.
TRNT1 held there is a separate stock, drawn from the reader pool that
PRORP, the purine 9 writer and ELAC2 (l03_rna19) also use. Magnesium
is buffered, so the limiting partner is TRNT1 or the platform.
The model releases each tRNA between steps. The structures suggest it
can stay bound, which this limited case does not follow.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l03_slc25a36 import ctp_m
from runs.contributions.l03_trmt10c import paired
from runs.contributions.l03_trmt61b import trna
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixCtpAccess(Component):
    source = "Retain the common 3/T ceiling as other tRNAs join Leu and POLRMT."
    ctp: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(ctp, capacity=ceiling * ctp, grant=proportional)


class MatrixEndCompletion(Component):
    source = (
        "EC 2.7.7.72. Borrow POLRMT addition scale, 1/T at unit enzyme "
        "and nucleotide amounts. Assume dilute equivalent end classes, "
        "fast enzyme reuse, and a common CTP ceiling of three unit "
        "demands per T counting POLRMT and both TRNT1 cytidylations. "
        "TRNT1 held on the platform adds the same three nucleotides. "
        "Assume the free coefficient there, since a gain is not "
        "established. Set assisted per cohort when one is measured."
    )
    enzyme: Stock = reads_amount(U)
    platform: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    assisted = parameter(1 / (U * U * T), nonnegative=True)
    _catalyst = activity * enzyme + assisted * platform
    add_c = cycle(
        rate=_catalyst * initial * ctp,
        per_cycle=[spend(1, initial), spend(1, ctp), form(1, first), form(1, ppi)],
        publish_extent=True,
    )
    add_cc = cycle(
        rate=_catalyst * first * ctp,
        per_cycle=[spend(1, first), spend(1, ctp), form(1, second), form(1, ppi)],
        publish_extent=True,
    )
    finish = cycle(
        rate=_catalyst * second * atp,
        per_cycle=[spend(1, second), spend(1, atp), form(1, mature), form(1, ppi)],
        publish_extent=True,
    )


class CcaPlatformAssembly(Component):
    source = (
        "CPX-26028. One TRNT1 per assembled TRMT10C pair and SDR5C1 "
        "tetramer. Assume 1 U affinity with 1/T release, as for ELAC2 in "
        "l03_rna19 and PRORP recruitment in l03_prorp. A platform holding "
        "TRNT1 leaves the reader pool, and held TRNT1 escapes free loss. "
        "Assume TRNT1 and ELAC2 exclude each other at the 3' end."
    )
    reader: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=bind * reader * transferase,
                     per_cycle=[spend(1, reader), spend(1, transferase), form(1, held)],
                     publish_extent=True)
    separate = cycle(rate=release * held,
                     per_cycle=[spend(1, held), form(1, reader), form(1, transferase)])


active, cut, first, second = (
    cell.stock(matrix, name, U) for name in (
        "active_trnt1", "mt_leu_uur_trimmed", "mt_leu_uur_plus_c", "mt_leu_uur_plus_cc",
    )
)
held = cell.stock(matrix, "trmt10c_sdr5c1_trnt1", U)
completion = MatrixEndCompletion(enzyme=active, platform=held, initial=cut, first=first, second=second,
                                 mature=trna, ctp=ctp_m, atp=atp_m, ppi=ppi)
# Newly supplied TRNT1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_trnt1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as trnt1_location
from runs.nuclear_inventory import cell as trnt1_inventory
from runs.contributions.l09_turnover import Access as trnt1_access
trnt1_unloaded = trnt1_inventory.stock(trnt1_location, "trnt1_unloaded", U)
trnt1_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    completion, MatrixCtpAccess(ctp=ctp_m),
    CcaPlatformAssembly(reader=paired, transferase=active, held=held).named("l03_cca_platform_assembly"),
    Access(pool=active).named("free_matrix_trnt1_access"),
    synthesis(trnt1_unloaded, 0.05 * U / T, source="Assume effective delivery balances 1 U matrix TRNT1."),
    degradation(trnt1_unloaded, trnt1_retirement, source="Borrow TRMT61B mean life of 20 T."),
)
# Free plus held TRNT1 is the matrix total. Vary TRMT10C and compare
# CCA ends, PPi and CTP left for POLRMT with leader and trailer release.
start: dict[Stock, Quantity] = {active: 1 * U, held: 0 * U, cut: 0 * U, first: 0 * U, second: 0 * U}
start[trnt1_unloaded] = 0 * U
parts = (*parts,
    trnt1_access(pool=trnt1_unloaded).named("bl_trnt1_unloaded_access"),
)
