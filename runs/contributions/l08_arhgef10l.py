"""Q9HCE6. PMID 16112081 reports cytosolic GrinchGEF and
RhoA exchange in vitro. Select access to membrane RhoA and a
transient nucleotide-free complex, by analogy with the Dbs
RhoA structure PDB 1LB1. Use instead of a pulse of unnamed GEF.

At equal total free guanine nucleotides vary GTP fraction and
compare KCTD13 tagging of GDP-RhoA and DIAPH1 elongation. Include
complex in prenyl, RhoA and GEF totals. GDP returns on unsuccessful
exchange. Existing ARHGAP18 owns hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l02_arhgap18 as rho
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NucleotideChoice(Component):
    source = (
        "Assume encounter releases GDP at 1/(U T) matching unit "
        "RhoSwitch activation. Equal rebinding constants make free "
        "GTP:GDP the determinant of successful exchange."
    )
    enzyme: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=k * enzyme * off,
                    per_cycle=[move(1, off, empty), spend(1, enzyme), form(1, gdp)])
    reverse = cycle(rate=k * empty * gdp,
                    per_cycle=[move(1, empty, off), form(1, enzyme), spend(1, gdp)])
    activate = cycle(rate=k * empty * gtp, per_cycle=[move(1, empty, on), form(1, enzyme), spend(1, gtp)],
                     publish_extent=True)


free = cell.stock(cytosol, "active_arhgef10l", U)
pair = cell.stock(cytosol, "nucleotide_free_rhoa_arhgef10l", U)
parts: tuple[Component, ...] = (
    NucleotideChoice(enzyme=free, off=rho.membrane, on=rho.signal, empty=pair, gtp=rho.gtp, gdp=rho.gdp),
    Access(pool=pair).named("arhgef10l_nucleotide_choice"),
    Access(pool=free).named("arhgef10l_access"),
    synthesis(free, 0 * U / T, source="Optional competent GEF pulse."),
    degradation(free, 0.05 / T, source="Borrow AKAP-Lbc free lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, pair: 0 * U}
