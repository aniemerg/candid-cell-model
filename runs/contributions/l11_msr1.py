"""Macrophage sterol salvage from a dilute modified LDL tracer pulse.

Count one intact cholesteryl oleate tracer per particle and one effective
MSR1 binding unit per captured particle. Track outside, bound, lysosomal
ester and sterol plus cumulative export. NPC2 and NPC1 hand freed sterol
to the late endosome limiting membrane pool of l11_stard3, and STARD3 or
ORP1L contacts (l09_orp1l_egress) carry it to the ER. Other lipid and
apoprotein components are outside the tracer balance. No sustained lipid
loading.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l11_stard3 import late
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Scavenging(Component):
    source = (
        "Reactome R-HSA-2173778, PMID 6088540 human monocyte macrophage "
        "modified LDL recognition. Assume one tracer-bearing oxidized "
        "LDL per receptor site, borrow l08_ldlr capture and release, "
        "lump internal transit and receptor recycling into 2 T."
    )
    particle: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * particle * receptor,
                 per_cycle=[move(1, particle, bound), spend(1, receptor)])
    leave = cycle(rate=release * bound,
                  per_cycle=[move(1, bound, particle), form(1, receptor)])
    deliver = cycle(rate=uptake * bound,
                    per_cycle=[move(1, bound, ester), form(1, receptor)], publish_extent=True)


class LysosomalSalvage(Component):
    source = (
        "PMID 18312718 human macrophage lipoprotein ester hydrolysis. "
        "UniProt P38571 LIPA. Assume buffered water and acidic lumen, "
        "one free sterol and oleate per ester. Assume NPC2/NPC1 transfer "
        "capacity supplies the limiting membrane, with ER delivery left "
        "to contacts (PMID 28564600). At unit enzyme match 2 T uptake "
        "delay for hydrolysis and export."
    )
    lipase: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    oleate: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    limiting: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * lipase * ester,
                   per_cycle=[move(1, ester, sterol), form(1, oleate)])
    export = flow(source=sterol, target=limiting, rate=transfer * carrier * sterol, publish_total=True)


particle, receptor, bound = (
    cell.stock(cytosol, name, U) for name in ("outside_oxldl_tracer", "surface_msr1", "msr1_oxldl")
)
lipa, ester, sterol, oleate, carrier = (
    cell.stock(lysosome, name, U) for name in
    ("active_lipa", "cholesteryl_oleate", "free_cholesterol", "oleate", "npc2_npc1_capacity")
)
capture = Scavenging(particle=particle, receptor=receptor, bound=bound, ester=ester)
salvage = LysosomalSalvage(lipase=lipa, ester=ester, sterol=sterol,
                           oleate=oleate, carrier=carrier, limiting=late)
parts: tuple[Component, ...] = (
    capture, salvage,
    *(part for protein in (lipa, carrier) for part in (
        synthesis(protein, 0.1 * U / T, source="Assume delivery balances loss at 1 U."),
        degradation(protein, 0.1 / T, source="Assume 10 T lifetime, five transit intervals."),
    )),
)
start: dict[Stock, Quantity] = {
    particle: 0 * U, receptor: 0 * U, bound: 0 * U, lipa: 1 * U, ester: 0 * U,
    sterol: 0 * U, oleate: 0 * U, carrier: 1 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_lipa = measured_lifetime("LIPA", lipa)
parts = life_lipa.renew(parts)
start.update(life_lipa.start)
