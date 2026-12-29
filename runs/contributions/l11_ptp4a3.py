"""Compete for CNNM4 sites with free PRL3 and PRL2.

Compare magnesium retention with equal phosphotyrosine tracer and
varying PRL3. Count both CNNM complexes toward total sites, and each
PRL phosphocysteine toward the transferred phosphate balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_ptp4a1 import PrlTurnover, substrate, product
from runs.contributions.l11_ptp4a2 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PrlThree(PrlTurnover):
    source = (
        "O75365 RHEA:10684 PMC5283600 PRL phosphocysteine cycle. "
        "Borrow PRL1 tracer 1/T transfer at unit enzyme, 20 T "
        "hydrolysis time and 2/T enzyme access. Water buffered."
    )


class CnnmInhibition(Component):
    source = (
        "PMC5283600 HEK293 magnesium efflux inhibited by wild-type "
        "PRL3 binding CNNM4. Assume full inhibition while bound, "
        "phosphocysteine exclusion, and PRL2-like unit binding rate "
        "and 2 T residence. Allow two site turnovers/T."
    )
    enzyme: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)
    bind = cycle(rate=binding * enzyme * available,
                 per_cycle=[move(1, available, complex_pool), spend(1, enzyme)], publish_extent=True)
    detach = cycle(rate=release * complex_pool,
                   per_cycle=[move(1, complex_pool, available), form(1, enzyme)])


enzyme, modified, held = (
    cell.stock(cytosol, name, U) for name in ("active_ptp4a3", "ptp4a3_phosphocysteine", "cnnm4_prl3")
)
parts: tuple[Component, ...] = (
    PrlThree(free=enzyme, intermediate=modified, substrate=substrate, product=product, phosphate=phosphate_c),
    CnnmInhibition(enzyme=enzyme, available=site, complex_pool=held),
    synthesis(enzyme, 0 * U / T, source="Optional membrane PRL3 pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow PRL2 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, modified, held)}
