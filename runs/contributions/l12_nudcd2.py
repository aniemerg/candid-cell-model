"""Q8WVJ2. PMID 20133715 supports NudCL2 association with LIS1
and HSP90 and maintenance of LIS1 abundance. Represent a labile
monomer subset prior to dimerization. The state of the endogenous
client during protection is unresolved. Only this optional cohort
needs rescue. Use the exchangeable l06_pafah dimers for motor loading.

Compare LIS1-assisted Rab6 transport and PAF hydrolysis after replacing
one free dimer with two labile chains. Vary available NUDCD2. Each
occupied complex holds one client, one helper and two HSP90AA1 chains.
Include two client chains per dimer through all downstream complexes.
Account for losses of unrescued client and free helper separately.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_unc45a import MotorFolding
from runs.contributions.l06_pafah import beta_pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LisStabilization(MotorFolding):
    source = (
        "Borrow UNC45A shared HSP90 cycle, 1 T capture and rescue "
        "at unit inputs, 2 T abort and one effective ATP per rescue. "
        "Both chaperones return intact."
    )


class LisPairing(Component):
    source = "Assume stable pairing at the unit encounter scale with identical-chain symmetry."
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=bind * chain * chain / 2,
                     per_cycle=[spend(2, chain), form(1, pair)], publish_extent=True)


helper, client, held, stable = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_nudcd2", "labile_lis1", "nudcd2_hsp90_lis1", "stable_lis1_monomer",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=client).named("labile_lis1_access"),
    LisStabilization(client=client, helper=helper, dimer=empty, bound=held, mature=stable,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
    LisPairing(chain=stable, pair=beta_pair),
    synthesis(helper, 0 * U / T, source="Optional NUDCD2 supply."),
    degradation(helper, 0.1 / T, source="Borrow UNC45A free lifetime of 10 T."),
    degradation(client, 0.5 / T, source="Assume labile client loss on the 2 T abort scale."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
