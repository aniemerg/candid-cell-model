"""Q96BR5. Can reductant availability spare a COX17 oxidation cycle?

PMID 35210360 reports 1.06 +/- 0.03 hemes per COA7 by ICP-MS
and in vitro SCO1 disulfide reduction. Resolve IMS loading.
Count two one-electron heme oxidations per disulfide as net bookkeeping,
not a physical dimer. No physiological reductant assigned. PMC2383975
motivates a second, copper-only transfer to already reduced SCO1.
This returns two-bridge COX17 for reuse alongside the existing coupled
route yielding three-bridge COX17. Matrix indexes IMS stocks only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_ndufb10 import B10Oxidation, oxidized, reduced
from runs.contributions.l03_cyc1 import heme
from runs.contributions.l03_timm23_import import PamCompletion
from runs.expression_inventory import cytosol
from runs.contributions.l02_cox17 import sco, holo, loaded, two
from runs.contributions.l02_sco2 import apo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HemeAssistedCopper(Component):
    source = (
        "Assume buffered protons, a 1 T reduction at unit ferrous "
        "heme concentration and the same unit delivery as coupled "
        "transfer. One unresolved electron equivalent per recharging."
    )
    ferrous: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduction = parameter(1 / (U * U * T), nonnegative=True)
    recharge = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    restore = cycle(rate=recharge * donor * ferric,
                    per_cycle=[move(1, donor, spent), move(1, ferric, ferrous)])
    open_site = cycle(rate=reduction * ferrous * ferrous * disulfide,
                      per_cycle=[move(2, ferrous, ferric), move(1, disulfide, dithiol)],
                      publish_extent=True)
    donate = cycle(rate=transfer * cargo * dithiol,
                   per_cycle=[move(1, cargo, carrier), move(1, dithiol, product)], publish_extent=True)


ferrous, ferric, donor, spent = states = tuple(cell.stock(matrix, "ims_coa7_" + name, U)
    for name in ("heme_feii", "heme_feiii", "one_electron_donors", "spent_donors"))
# PMID 30885959 MIA40 import, PMID 35210360 five disulfides.
# Assume five sequential relay turnovers, one per bridge. No assignment
# of bond order. Each mixed state holds one relay and one client.
incoming = cell.stock(cytosol, "new_reduced_coa7", U)
folds = tuple(cell.stock(matrix, f"ims_coa7_{i}_ss", U) for i in range(1, 6))
mixed = tuple(cell.stock(matrix, f"ims_coa7_mixed_{i}", U) for i in range(1, 6))


class Coa7HemeLoading(PamCompletion):
    source = (
        "Assume capture at 1/(U T) of one ferrous heme b from the "
        "shared HCCS-accessible pool after completion of folding."
    )


parts: tuple[Component, ...] = (
    *(Access(pool=pool).named("coa7_" + name) for pool, name in (
        (sco, "disulfide_access"), (apo, "dithiol_access"),
        (ferrous, "feii_access"), (ferric, "feiii_access"),
    )),
    HemeAssistedCopper(ferrous=ferrous, ferric=ferric, donor=donor, spent=spent,
                       disulfide=sco, dithiol=apo, cargo=loaded, carrier=two, product=holo),
    synthesis(incoming, 0 * U / T, source="Conditional reduced COA7 supply."),
    *(B10Oxidation(client=before, ox=oxidized, mixed=held, folded=after, red=reduced)
      .named(f"coa7_bridge_{i}") for i, (before, held, after) in enumerate(
          zip((incoming, *folds[:-1]), mixed, folds), 1)),
    Coa7HemeLoading(subunit=folds[-1], partners=heme, channel=ferrous),
    *(degradation(pool, 0.05 / T, source="Borrow SCO2 20 T lifetime including cofactor loss.")
      for pool in (ferrous, ferric)),
)
# Vary reducing input at fixed COA7 and copper. Compare COX20 reuse
# and three-bridge accumulation. Both COA7 forms count one heme.
# Direct donation retains Cu in holo and returns one empty COX17.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, incoming, *folds, *mixed)}
