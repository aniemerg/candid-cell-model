"""Q92979 and Q9BVJ6. PMID 27798105 supports importin alpha/beta
transport of human EMG1 before UTP14A-dependent nucleolar recruitment.
Use KPNA1 as an illustrative alpha paralog. Leave alternate beta/7
transport within effective basal arrival. Follow a closed pulse of
already made EMG1 additional to that supply.

At fixed EMG1 and KPNA1 compare competing RPL4 cargo for arrival,
UTP14A allocation to DHX37 and 18S methylation. One loaded complex
holds both carriers. Count one EMG1 through import, recruitment and
localization until retirement. Use shared CAS and Ran return states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_emg1 import unlocalized
from runs.contributions import l08_kpna1 as imp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Emg1Import(Component):
    source = "Borrow KPNA1 1 T encounters at unit inputs. LRRC59 and KPNA1 own carrier allocation."
    cargo: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * cargo * alpha * beta,
                 per_cycle=[move(1, cargo, loaded), spend(1, alpha), spend(1, beta)])
    enter = cycle(rate=release * ran * loaded,
                  per_cycle=[move(1, loaded, arrived), move(1, ran, returned), form(1, nuclear)],
                  publish_extent=True)


cargo = cell.stock(cytosol, "free_emg1", U)
loaded = cell.stock(cytosol, "kpna1_kpnb1_emg1", U)
parts: tuple[Component, ...] = (
    Emg1Import(cargo=cargo, alpha=imp.alpha, beta=imp.target, loaded=loaded,
               ran=imp.ran_gtp, returned=imp.complexed, nuclear=imp.nuclear, arrived=unlocalized),
)
start: dict[Stock, Quantity] = {cargo: 0 * U, loaded: 0 * U}
