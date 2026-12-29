"""At matched Rab4A-GTP, uncoated patch and Rab5-GDP compare
early endosome formation with limiting RABEP1 or RABGEF1 messages.
Count two Rabaptin5 and one Rabex5 in each newly released GEF unit
including subsequent Rab4A and ECPAS occupancy. For isolated assembly
set bulk l11_tbc1d3 supply and initial GEF to zero, keep idle loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tbc1d3 import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class RabexAssembly(Component):
    source = (
        "Q9UJ41 PMID 24957337 structures with a Rabaptin5 C2-1 "
        "dimer relieve Rabex5 autoinhibition. Assume one effective "
        "GEF site per full-length dimer, stable after assembly. "
        "Omit weak free activity and independent membrane recruitment "
        "(PMC1995700) for the added cytosolic cohort. Use effective "
        "1 T unit-input pairing and capture as in Rab4A recruitment. "
        "Symmetry absorbed in the pairing coefficient."
    )
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    latent: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=pairing * monomer * monomer, per_cycle=[spend(2, monomer), form(1, dimer)])
    assemble = cycle(rate=binding * latent * dimer,
                     per_cycle=[move(1, latent, active), spend(1, dimer)], publish_extent=True)


names = ("rabgef1", "rabep1")
messages, inactive, busy, proteins = tuple(
    tuple(cell.stock(cytosol, name + suffix, U) for name in names)
    for suffix in ("_mrna", "_inactive_mrna", "_ribosomes", "_free_protein")
)
dimer = cell.stock(cytosol, "free_rabaptin5_dimer", U)
parts: tuple[Component, ...] = (
    RabexAssembly(monomer=proteins[1], dimer=dimer, latent=proteins[0], active=gef),
    *(part for name, msg, old, rib, product in zip(names, messages, inactive, busy, proteins) for part in (
        tr.MessageDecay(message=msg, inactive=old).named(name + "_decay"),
        tr.Translation(message=msg, free=tr.free, engaged=rib, product=product).named("translate_" + name),
        Access(pool=product).named(name + "_assembly_access"),
        degradation(product, 0.1 / T, source="Borrow mature Rabex5 10 T lifetime for free chains."),
    )),
    Access(pool=dimer).named("rabaptin5_dimer_access"),
    degradation(dimer, 0.1 / T, source="Borrow mature Rabex5 10 T lifetime for idle pairs."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*messages, *inactive, *busy, *proteins, dimer)}
