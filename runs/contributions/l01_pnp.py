"""PNP couples released phosphate to guanosine and tRNA-derived guanine.

Treat l06_queuine.guanine as accessible free base. During a guanosine
pulse its change is TGT release plus forward extent minus reverse extent
before any other salvage. Ribose 1-phosphate retains the consumed Pi.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l06_queuine import guanine
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GuanosineExchange(Component):
    source = (
        "R03 P00491 97389 (EXP, PMID 9305964), RHEA:13233. "
        "DOI 10.1111/j.1742-4658.2006.05155.x describes equilibrium "
        "favoring nucleoside synthesis. Assume a twofold reverse bias at "
        "equal inputs and one forward turnover per T at unit substrates. "
        "Unsaturated effective rates omit other purine nucleosides."
    )
    enzyme: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    ribose: Stock = reads_amount(U)
    forward = parameter(1 / (U * U * T), nonnegative=True)
    reverse = parameter(2 / (U * U * T), nonnegative=True)
    split = cycle(
        rate=forward * enzyme * nucleoside * pi,
        per_cycle=[move(1, nucleoside, base), move(1, pi, ribose)], publish_extent=True,
    )
    rebuild = cycle(
        rate=reverse * enzyme * base * ribose,
        per_cycle=[move(1, base, nucleoside), move(1, ribose, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_pnp", U)
guanosine = cell.stock(cytosol, "guanosine", U)
ribose = cell.stock(cytosol, "ribose_1_phosphate", U)
exchange = GuanosineExchange(
    enzyme=active, nucleoside=guanosine, pi=phosphate_c, base=guanine, ribose=ribose,
)
# PNP forms a 3-chain enzyme. Mature PNP counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
pnp_assembly = homomer(
    "PNP", cytosol, active, ((1, 1, 2), (1, 2, 3)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P00491 (PNP), RHEA:27646. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(pnp_assembly.chain, 0.05 * U / T, source="Steady assembly of a reference unit of PNP sites.")
loss = degradation(active, 0.05 / T, source="Assume a 20 T lifetime as for FTCD.")
parts: tuple[Component, ...] = (exchange, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, guanosine: 0 * U, ribose: 0 * U}


# PNP delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "PNP", pnp_assembly.chain, route="folding", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *pnp_assembly.parts)
start.update(pnp_assembly.start)
