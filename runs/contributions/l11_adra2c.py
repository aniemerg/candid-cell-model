"""At matched mature Golgi alpha2C and noradrenaline vary active
Rap1A. Compare NET entry and available filamin. Count carrier in
FLNC and receptor totals and occupied receptor in ligand totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l05_rap1a import active
from runs.contributions.l08_net import external
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gpr171 import BigLenResponse, resting, active as gi, gtp, gdp
from runs.contributions.l12_flnc import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FilaminDelivery(Component):
    source = (
        "P18825 PMC3798683 microvascular smooth muscle Rap1A and "
        "filamin-2 dependent surface translocation. Treat mobile FLNC "
        "as permissively modified with ROCK available. Use active Rap1A "
        "as an upstream cue, no direct binding. Assume one dimer reserved "
        "per receptor until delivery and catalytic track access. At 1 U "
        "Rap1A match unit association of sarcoglycan contact. Borrow "
        "0.5/T secretory transit at saturating filaments, midpoint 1 U."
    )
    golgi: Stock = reads_amount(U)
    rap: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=capture * rap * golgi * free,
                 per_cycle=[move(1, golgi, loaded), spend(1, free)])
    deliver = cycle(rate=transit * loaded * tracks / (tracks + 1 * U),
                    per_cycle=[move(1, loaded, receptor), form(1, free)], publish_extent=True)


class AlphaTwoC(BigLenResponse):
    source = (
        "P18825 Gi/o coupling, PMID 2842764. Use the BigLEN ligand "
        "position for noradrenaline. Assume Gi2 access and borrow "
        "1 T exchange at unit inputs and 2 T ligand dwell."
    )


golgi, loaded, receptor, bound = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "golgi_adra2c", "flnc_adra2c_carrier", "surface_adra2c", "noradrenaline_adra2c",
    )
)
parts: tuple[Component, ...] = (
    FilaminDelivery(golgi=golgi, rap=active, free=dimer, loaded=loaded, tracks=filament, receptor=receptor),
    AlphaTwoC(peptide=external, free=receptor, bound=bound, ready=resting, active=gi, gtp=gtp, gdp=gdp),
    Access(pool=receptor).named("adra2c_access"),
    synthesis(golgi, 0 * U / T, source="Optional mature Golgi receptor pulse."),
    degradation(receptor, 0.05 / T, source="Borrow free M2 20 T surface lifetime after delivery."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
