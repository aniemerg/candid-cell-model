"""Assemble additional Golgi phosphotransferase for shared IDS marking.

Compare COPII occupancy and IDS uncovering at matched GNPTAB and
varying GNPTG. Count two precursors and two gamma chains through
transport. Count each released active site as one alpha-beta-gamma
equivalent, including existing basal supply and turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_srebp1_release import s1p
from runs.contributions.l09_gnptab import active
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RecognitionAssembly(Component):
    source = (
        "Q9UJJ9 PMC2823453 recombinant human alpha2-beta2-gamma2 "
        "complex. Resolve only the gamma-containing supplement. "
        "Gamma aids hydrolase recognition and is not the catalyst. "
        "Assume one gamma dimer per precursor pair before COPII, "
        "0.5 U dimer/T at unit chains and 1 T unit association. "
        "PMID 21719679 site-1 protease activation. Assume independent "
        "cuts at 1/T each at unit S1P, both required before exposing "
        "two sites to l09_gnptab. Water implicit."
    )
    gamma: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    precursor_pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    assembly = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=pairing * gamma * gamma, per_cycle=[spend(2, gamma), form(1, dimer)])
    bind = cycle(rate=assembly * dimer * precursor_pair,
                 per_cycle=[move(1, dimer, complete), spend(1, precursor_pair)])
    first = cycle(rate=2 * cleavage * enzyme * golgi, per_cycle=[move(1, golgi, partial)])
    second = cycle(rate=cleavage * enzyme * partial, per_cycle=[spend(1, partial), form(2, sites)],
                   publish_extent=True)


gamma, dimer, precursor_pair, complete, loaded, outbound, golgi, partial = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_free_gnptg", "er_gnptg_dimer", "er_gnptab_precursor_pair", "er_gnptab_gnptg",
        "copii_gnptab_gnptg", "outbound_gnptab_gnptg", "golgi_uncut_gnptab_gnptg", "golgi_half_cut_gnptab_gnptg"))
parts: tuple[Component, ...] = (
    RecognitionAssembly(gamma=gamma, dimer=dimer, precursor_pair=precursor_pair, complete=complete,
                        golgi=golgi, enzyme=s1p, partial=partial, sites=active).named("gnptg_recognitionassembly"),
    Budding(cargo=complete, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("gnpt_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
