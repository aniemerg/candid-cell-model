"""Q0IIM8. At matched endosomal RAB11B vary TBC1D8B and compare
RAB11B-GTP left for MYO5A docking, the TBC1D14 scaffold and WDR44.
TBC1D8B meets active RAB11B and, as its probable GAP, returns it to
the GDP state. The cell had RAB11B only as a preloaded GTP pulse, so
this file also adds its GDP state and a slow reload that stands for
the unnamed exchange factor. Each reset keeps GDP on RAB11B and
releases one phosphate. Each reload swaps that GDP for one GTP from
the shared pools. TBC1D8B is retained. Podocyte context, conditional
on the TBC1D8B supply.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab11b import rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RecyclingRabReset(Component):
    source = (
        "PMID 30661770 (Dorval 2019, patient fibroblasts, cultured "
        "podocytes and binding assays) TBC1D8B binds active RAB11B, "
        "and its loss raises RAB11-dependent recycling. UniProt "
        "Q0IIM8, probably a RAB11B GAP. The catalytic step itself "
        "is inferred (GO IBA), not measured. Assumed: borrowed "
        "1/(U T) dilute GAP coefficient as for the Rho and Rac GAPs "
        "of this cell, water buffered."
    )
    enzyme: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    reset = cycle(rate=efficiency * enzyme * on,
                  per_cycle=[move(1, on, off), form(1, pi)], publish_extent=True)


class RecyclingRabReload(Component):
    source = (
        "Assumed effective exchange. No RAB11B exchange factor has "
        "a stock here, so a 0.5/(U T) reload at unit GTP absorbs "
        "its abundance, its encounter and GDP release. Replaceable "
        "once an exchange factor is added. With no TBC1D8B and no "
        "RAB11B-GDP this does nothing, so earlier runs are unchanged."
    )
    off: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    loading = parameter(0.5 / (U * T), nonnegative=True)
    reload = cycle(rate=loading * off * donor,
                   per_cycle=[move(1, off, on), move(1, donor, displaced)], publish_extent=True)


# Owned here: TBC1D8B and the RAB11B GDP state. RAB11B-GTP keeps its owner
# (l11_rab11b) and its one policy (rab_access in l11_tbc1d14).
# Measured, not used as a rate: 35.5 and 33.6 h half-lives in non-dividing
# primary human hepatocytes (PMID 29449567, Data 2 row 7489). Hours are not
# mapped to T here, so the loss below is a borrowed 20 T lifetime.
enzyme = cell.stock(cytosol, "cytosolic_tbc1d8b", U)
rab_gdp = cell.stock(cytosol, "endosomal_rab11b_gdp", U)
parts: tuple[Component, ...] = (
    RecyclingRabReset(enzyme=enzyme, on=rab, off=rab_gdp, pi=phosphate_c).named("l06_tbc1d8b_rab11b_reset"),
    RecyclingRabReload(off=rab_gdp, on=rab, donor=gtp, displaced=gdp).named("l06_rab11b_effective_reload"),
    synthesis(enzyme, 0 * U / T, source="Optional TBC1D8B supply. No Translation makes it yet."),
    degradation(enzyme, 0.05 / T, source="Borrow the 20 T soluble lifetime used for TBC1D14."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, rab_gdp: 0 * U}
