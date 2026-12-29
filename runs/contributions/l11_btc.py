"""Compare EGF capture and Cbl access at matched surface receptor
with or without membrane pro-BTC. Each release leaves one stub. Count
ligand domains in precursor, soluble, bound, twice the dimer and twice
commitment extent. Track activated receptor chains through the existing
sorting route without resolving ligand fate beyond commitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l09_egf import surface, receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BtcRelease(Component):
    source = (
        "P35070 PMC2172154 constitutive betacellulin shedding in "
        "mouse fibroblasts requires ADAM10. Extrapolate to a human "
        "surface pulse at 1 T per unit enzyme, water buffered. "
        "PMID 19531065 ligand-specific endocytic EGFR sorting. Select "
        "the EGFR homodimer branch only, adopting l09_egf 2:2 "
        "stoichiometry, rates and Tyr1045 commitment as hypotheses. "
        "Assume access to a shared extracellular boundary, no mixed "
        "ligand dimers or alternative ERBB partners."
    )
    protease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    shed = cycle(rate=cleavage * protease * precursor,
                 per_cycle=[move(1, precursor, stub), form(1, soluble)])
    capture = cycle(rate=binding * soluble * target,
                    per_cycle=[move(1, target, bound), spend(1, soluble)])
    release = cycle(rate=off * bound, per_cycle=[move(1, bound, target), form(1, soluble)])
    assemble = cycle(rate=pairing * bound * bound, per_cycle=[spend(2, bound), form(1, pair)])
    separate = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(2, bound)])
    commit = cycle(rate=transfer * pair * atp,
                   per_cycle=[spend(1, pair), form(2, marked), move(2, atp, adp)], publish_extent=True)


precursor, stub, soluble, bound, pair = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_pro_btc", "btc_stub", "extracellular_btc", "btc_egfr", "btc_egfr_pair",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("btc_egfr_access"),
    Access(pool=pair).named("btc_dimer_access"),
    BtcRelease(protease=adam10, precursor=precursor, stub=stub, soluble=soluble, target=surface,
               bound=bound, pair=pair, marked=receptor, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
