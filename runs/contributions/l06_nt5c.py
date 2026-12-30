"""Compare NT5C supply at equal DCTD input and follow TYMS folate use.
Add deoxyuridine to the dCMP through dTTP balance in l01_dctd.
Each hydrolysis returns one phosphate to the cytosol.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share,
)
from runs import expression_sources
from runs.contributions.l01_mthfr import dump
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicDumpHydrolysis(Component):
    source = (
        "Q8TCD5 GO:0046079 and GO:0002953. Human UniProt Q8TCD5 "
        "reports preference for dUMP. Restrict to the 5-prime substrate "
        "with implicit water and permissive metal availability. Assume "
        "1 U half-saturation, 1/T turnover and 2/T common dUMP access."
    )
    enzyme: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    access = share(nucleotide, capacity=ceiling * nucleotide, grant=proportional)
    hydrolyze = cycle(
        rate=turnover * enzyme * nucleotide / (1 * U + nucleotide),
        per_cycle=[move(1, nucleotide, nucleoside), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nt5c", U)
durd = cell.stock(cytosol, "deoxyuridine", U)
parts: tuple[Component, ...] = (
    CytosolicDumpHydrolysis(enzyme=active, nucleotide=dump, nucleoside=durd,
                            phosphate=phosphate_c),
    synthesis(active, 0.01 * U / T, source="Assume delivery maintaining 0.1 U NT5C."),
    degradation(active, 0.1 / T, source="Assume mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U, durd: 0 * U}


# NT5C (UniProt Q8TCD5, RHEA:11080) supplies the cytosol pool read by
# CytosolicDumpHydrolysis.
# Assume effective cytosolic competence at chain release. Direct one chain to the free pool
# before assembly of 2 copies. Only the assembled pool supplies activity.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NT5C", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
