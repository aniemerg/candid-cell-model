"""PMID 17719545, CEP97 recruits CP110. PMID 30375385, human
RPE-1 cells, MPP9 controls centriolar localization through CEP97.
Use the pre-ciliation interval with a finite supply of competent
MPP9. Reuse l12_cp110 timing hypothesis: a capped mother delays
NPHP5 access without assuming overlapping molecular binding sites.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_cp110 import capped, cp110, cep97
from runs.contributions.l11_nphp5 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MotherCap(Component):
    source = (
        "Assume reversible 1:1 CP110-CEP97 association before MPP9 "
        "capture. Borrow MARK4 encounter and escape times of 1 and "
        "4 T at unit partners. Pool MPP9 localization and pair docking "
        "at 1/T at unit inputs. Retain until TTBK2-dependent clearance. "
        "Use one CEP290 opportunity per mother as in l12_cp110."
    )
    adaptor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    mpp9: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)
    partition = share(pair, capacity=limit * pair, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * adaptor * partner,
                 per_cycle=[move(1, adaptor, pair), spend(1, partner)])
    detach = cycle(rate=release * pair, per_cycle=[move(1, pair, adaptor), form(1, partner)])
    cap = cycle(rate=capture * available * mpp9 * pair,
                per_cycle=[move(1, available, assembled), spend(1, mpp9), spend(1, pair)],
                publish_extent=True)


pair = cell.stock(cytosol, "mobile_cep97_cp110", U)
mpp9 = cell.stock(cytosol, "competent_mpp9", U)
parts: tuple[Component, ...] = (
    MotherCap(adaptor=cep97, partner=cp110, pair=pair, mpp9=mpp9, available=sites, assembled=capped),
)
# Compare NPHP5 arrival at matched CP110 and MPP9 under different CEP97
# inputs. Both capped states and pair retain one each of CEP97 and CP110.
start: dict[Stock, Quantity] = {pair: 0 * U, mpp9: 0 * U}
