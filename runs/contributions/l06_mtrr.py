"""Q9UBK8, RHEA:23908 in the reductive direction, PMC1480432.
Move part of initial holo-MTR to inactive cob(II)alamin-MTR.
Compare methionine synthesis and MARS1 availability with equal SAM
and different NADPH inputs. Two single-electron recoveries and two
methyl transfers per NADPH, grouped for electron accounting only.
Bound B12 remains with its MTR. No oxidative incidence inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l10_mtr import active as holo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class MtrRecovery(Component):
    source = (
        "PMID 17892308, human reductase coenzyme kinetics. Borrow "
        "apparent NADPH Km 2.89 micromolar as a sensitivity scale "
        "at assumed 10 micromolar/U. Do not apply NADH Km of 3540 "
        "micromolar or infer a cellular MTR recovery rate. Assume "
        "unit SAM and client half-responses, rapid SAM exchange, "
        "buffered protons, and one recovery/T per saturated MTRR."
    )
    enzyme: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    reductant: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter(0.289 * U, within=(0.001, 1000))
    turnover = parameter(0.5 / T, nonnegative=True)
    recover = cycle(
        rate=turnover * enzyme * inactive / (1 * U + inactive)
             * reductant / (half + reductant) * donor / (1 * U + donor),
        per_cycle=[move(2, inactive, active), move(1, reductant, oxidized), move(2, donor, spent)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_mtrr", U)
inactive = cell.stock(cytosol, "cob_ii_alamin_mtr", U)
# Newly supplied MTRR must acquire FAD before catalysis.
# The initial competent amount already includes its ligand. bl_cof_mtrr
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as mtrr_location
from runs.nuclear_inventory import cell as mtrr_inventory
from runs.contributions.l09_turnover import Access as mtrr_access
mtrr_unloaded = mtrr_inventory.stock(mtrr_location, "mtrr_unloaded", U)
mtrr_retirement = 0.05 / T

# MTRR (UniProt Q9UBK8, RHEA:23908) supplies the cytosol pool read by MtrRecovery.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "MTRR", mtrr_unloaded, 0.05 * U / T,
    source='Assume unit idle MTRR with both flavins.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    MtrRecovery(enzyme=active, inactive=inactive, active=holo, reductant=nadph,
                oxidized=nadp, donor=sam, spent=sah),
    *expression_birth.parts,
    degradation(mtrr_unloaded, mtrr_retirement, source="Borrow 20 T MTR lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, inactive: 0 * U}
start.update(expression_birth.start)
start[mtrr_unloaded] = 0 * U
parts = (*parts,
    mtrr_access(pool=mtrr_unloaded).named("bl_mtrr_unloaded_access"),
    mtrr_access(pool=active).named("bl_mtrr_competent_access"),
)

parts = (*parts, *shared_draws(inactive))
