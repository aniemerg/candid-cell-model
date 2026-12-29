"""Presynaptic NTT4 shares the ProT and SNAT1 baths.

Compare prolyl and glutaminyl tRNA charging while varying the other
amino acid. One sodium enters per neutral cargo in this pulse. Track
the pump cost independently. No simultaneous vesicular import.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_snat1 import outside, glutamine
from runs.contributions.l06_pat1 import free
from runs.contributions.l08_prot import bath
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NTT4Entry(Component):
    source = (
        "Q9H1V8 RHEA:28967. S0301008225000760 mouse presynaptic Gln "
        "supply. PMC2659202 surface chimera uptake pH 8.5, chloride "
        "independent, Pro Km 0.36 mM (360 U at ProT 1 µM/U), Gln "
        "5.2 mM (5.2 U at SNAT1 1 mM/U). Transfer only relative Vmax "
        "10/17.6 and apparent affinities to competing substrates. "
        "Assume inward 1 Na coupling for both, SNAT1 0.3/T Gln "
        "turnover at 3 U Na, 2/T proline access."
    )
    carrier: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    gln: Stock = reads_amount(U)
    inside_pro: Stock = reads_amount(U)
    inside_gln: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pro, capacity=ceiling * pro, grant=proportional)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    ratio = parameter(10 / 17.6, nonnegative=True)
    _p = pro / (360 * U)
    _q = gln / (5.2 * U)
    _rate = activity * carrier * na_o / (1 + _p + _q)
    load_pro = cycle(rate=_rate * ratio * _p,
                     per_cycle=[move(1, pro, inside_pro), move(1, na_o, na_i)], publish_extent=True)
    load_gln = cycle(rate=_rate * _q,
                     per_cycle=[move(1, gln, inside_gln), move(1, na_o, na_i)], publish_extent=True)


active = cell.stock(cytosol, "surface_slc6a17", U)
parts: tuple[Component, ...] = (
    NTT4Entry(carrier=active, pro=bath, gln=outside, inside_pro=free, inside_gln=glutamine,
              na_o=sodium_out, na_i=sodium_in),
    synthesis(active, 0 * U / T, source="Optional presynaptic surface cohort."),
    degradation(active, 0.1 / T, source="Assume 10 T surface residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
