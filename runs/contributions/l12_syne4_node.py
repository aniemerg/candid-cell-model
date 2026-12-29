"""Compare kinesin recruitment versus lamin-associated SUN2 capture
at matched total trimers. Replace preassembled l01_syne4 input with
outer membrane nesprin-4 chains. Count three SYNE4 and one SUN2
trimer per half, twice those amounts per free or occupied node.
Envelope contacts use the existing cytosolic-face convention.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_sun2 import sun
from runs.contributions.l01_syne4 import nodes
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NesprinNode(Component):
    source = (
        "CPX-7674 SUN2:SYNE4 stoichiometry. Transfer the SUN1-KASH4 "
        "head-to-head geometry (PMID 33058875) to SUN2 as an assumption. "
        "Use trimer units as in l01_kash6. Lump loading of three chains "
        "into one effective encounter at 1/(U T) per chain set, "
        "2 T residence. Assume stable pairing with 1 T half-unit "
        "depletion at unit input. Buffer three luminal Zn per full node."
    )
    trimer: Stock = reads_amount(U)
    chains: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    load = cycle(rate=capture * trimer * chains / 3,
                 per_cycle=[spend(1, trimer), spend(3, chains), form(1, half)])
    leave = cycle(rate=release * half,
                  per_cycle=[spend(1, half), form(1, trimer), form(3, chains)])
    join = cycle(rate=pairing * half * half, per_cycle=[spend(2, half), form(1, complete)],
                 publish_extent=True)


chains = cell.stock(cytosol, "envelope_syne4_chains", U)
half = cell.stock(cytosol, "sun2_syne4_half_node", U)
parts: tuple[Component, ...] = (
    NesprinNode(trimer=sun, chains=chains, half=half, complete=nodes),
    Access(pool=half).named("syne4_half_access"),
)
start: dict[Stock, Quantity] = {chains: 0 * U, half: 0 * U}
