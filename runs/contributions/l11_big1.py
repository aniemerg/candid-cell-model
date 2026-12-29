"""ARL1 couples retrograde tether availability to AP1A recruitment.
Compare l09_ap1_vamp4 platforms and PHETA docking at equal ARL1.
Count one ARL1 per docked BIG1 and one guanine nucleotide per ARF1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_arfrp1 import local
from runs.contributions.l11_arf1 import inactive, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class TransGolgiExchange(Component):
    source = (
        "R-HSA-350769. PMID 22291037 mammalian BIG1/2 targeting requires "
        "ARL1. Choose BIG1, assume 1:1 active recruitment and GBF1 docking "
        "rates. Lump ARF1 capture and nucleotide exchange into a saturable "
        "step with assumed 1 U midpoints and one exchange/T per enzyme "
        "at unit inputs. Mix product with common Golgi ARF1-GTP for AP1 "
        "binding (PMID 9614177). No change to shared ARF1-GDP ceiling."
    )
    arl: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(4 / T, nonnegative=True)
    dock = cycle(rate=binding * arl * free, per_cycle=[move(1, free, docked), spend(1, arl)])
    release = cycle(rate=escape * docked, per_cycle=[move(1, docked, free), form(1, arl)])
    exchange = cycle(rate=turnover * docked * resting / (1 * U + resting) * donor / (1 * U + donor),
                     per_cycle=[move(1, resting, loaded), move(1, donor, released)], publish_extent=True)


free = cell.stock(cytosol, "free_arfgef1", U)
docked = cell.stock(cytosol, "tgn_arl1_gtp_big1", U)
parts: tuple[Component, ...] = (
    TransGolgiExchange(arl=local, free=free, docked=docked, resting=inactive, loaded=active,
                       donor=gtp, released=gdp),
    synthesis(free, 0 * U / T, source="Optional BIG1 pulse."),
    degradation(free, 0.1 / T, source="Borrow GBF1 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, docked: 0 * U}
