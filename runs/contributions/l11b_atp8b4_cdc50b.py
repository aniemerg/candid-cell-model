"""ATP8B4 finished on CDC50B: a fourth demand on one beta subunit, and a
pump whose transport substrate is honestly unresolved.

CPX-6306 (Complex Portal, human, ECO:0000353) is ATP8B4 Q8TF62 with
CDC50B Q3MIR4, one copy each. ATP8B4 was not in this cell at all.

Which component is limiting, and what competes for it. CDC50B, now with
four claims on it. The `er_free_cdc50b` pool that l11_cdc50b declares,
supplies, retires and allocates under `cdc50b_er_assembly_access` already
serves the ATP8B1 pairing (exported and delivered to the surface there),
the ATP8B2 pairing (feeding the PC flipping of l05_atp8b2) and the ATP8A1
pairing of l11b_atp8a1_cdc50b (feeding endosomal PS flipping). This
pairing is the fourth, and because ATP8B4 has no transport step here it is
a pure sink: supplying ATP8B4 chain takes CDC50B away from three pumps
that do move lipid, so outer-leaflet PC stays outer, lumenal PS stays
lumenal, and the EHD1 recruitment of l08_atp8a1 and the ABCA1, ABCB4 and
scramblase routes that read those leaflets all see it. That is the
downstream quantity this change moves, and it is fully accounted: every
chain and beta subunit is spent from a declared pool and retired by one
owner. Each complex also holds one unit of the shared COPII capacity while
in transit.

Why the beta subunit matters, and what the complex does. PMID 20961850
(Bryde, Hennrich, Verhulst, Devaux, Lenoir and Holthuis, J Biol Chem
2010;285:40562-72), one of this entry's references, shows that human
CDC50 proteins each bind multiple class-1 P4-ATPases, that in all cases
examined association with a CDC50 subunit is required for P4-ATPase export
from the ER, and that phosphorylation of the catalytically important
aspartate in ATP8B1 and ATP8B2 depends on their CDC50 subunit -- so the
beta is part of the transport machinery, not only an escort. That is why
assembly here gates ER export and why the unpaired chain is retired rather
than exported. PMID 20947505 (van der Velden et al., J Biol Chem
2010;285:40088-96), published a week earlier from a different group, adds
that these interactions are needed for abundance and localisation, and
that ATP8B4 shows partial plasma membrane localisation even without CDC50
coexpression but a large increase in plasma membrane abundance with
CDC50A. No lipid substrate is established for ATP8B4, so no transport
reaction is written: what it would flip is unknown here, not zero, and the
modelled action of the finished complex is to reach the surface and to
hold a CDC50B.

Conflicting evidence, recorded rather than resolved. The same PMID
20947505 reports that ATP8B1 and ATP8B2 co-immunoprecipitated with both
CDC50A and CDC50B, whereas ATP8B4, ATP8A1 and ATP8A2 associated only with
CDC50A, and that ATP8A1 and ATP8A2 translocated out of the ER on CDC50A
but not CDC50B coexpression. Taken alone that result says CPX-6306, and
CPX-6286 in l11b_atp8a1_cdc50b, should not form. The Complex Portal
curates both as ECO:0000353 physical-interaction complexes from the set
that includes PMID 20961850, whose conclusion is that each human CDC50
binds multiple class-1 pumps. The two studies are not reconciled here. The
implementation follows the curated complex, which is the assignment, and
this note is where a reader should look before treating the route as
established: it is the most replaceable thing in this file, and setting
the ATP8B4 chain supply to zero -- its default -- removes it entirely.

Quantities. Measured: none. All four references of the entry (PMID
27458383, PMID 20961850, PMID 30509129, PMID 26567335) are interaction and
localisation studies, and the Complex Portal gives only the 1:1
stoichiometry, which is what is used. No abundance or half-life
accompanied this complex. Borrowed, all from the family routes already in
the cell so no paralog gains an advantage the evidence does not support:
the 1/(U T) ER pairing of l08_atp10a, the l11_copii Budding and
post-Golgi dispatch rates, the 10 T surface pump lifetime of l05_atp8b2,
and the 0.2/T orphan-chain loss of l11_cdc50b. Assumed: that the finished
complex traffics like the other class-1 pairs. Limiting cases: pairing is
irreversible, as in every other assembly route here, so no beta subunit
is recovered; the partial CDC50-independent surface localisation PMID
20947505 reports for ATP8B4 is not modelled, so all surface ATP8B4 here
is paired, which overstates the beta dependence; and no catalytic cycle,
autophosphorylation or substrate is represented. Implemented without
execution on an illustrative U,T scale; silent until the chain is
supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_copii as coat
from runs.contributions.l08_atp10a import FlippaseAssembly
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_cdc50b import beta as free_cdc50b
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Atp8b4Assembly(FlippaseAssembly):
    source = (
        "CPX-6306 (ECO:0000353), one ATP8B4 with one CDC50B, with PMID "
        "20961850 for the requirement of a CDC50 subunit for ER export "
        "of class-1 P4-ATPases and for catalytic aspartate "
        "phosphorylation in the two cases it tested. Reuse the 1/(U T) "
        "ER pairing of l08_atp10a unchanged, so all four claims on the "
        "CDC50B pool meet it on identical terms. Irreversible, with no "
        "unpaired export: an ATP8B4 chain that finds no beta subunit is "
        "retired instead. See this file's notes for PMID 20947505, "
        "which reports ATP8B4 binding CDC50A and not CDC50B."
    )


# One ATP8B4 and one CDC50B in every state through to retirement.
chain, er, loaded, outbound, golgi, active = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_free_atp8b4", "er_atp8b4_cdc50b", "copii_atp8b4_cdc50b",
        "outbound_atp8b4_cdc50b", "golgi_atp8b4_cdc50b", "surface_atp8b4_cdc50b",
    )
)
parts: tuple[Component, ...] = (
    # Pairing competes with orphan retirement on the free chain.
    Access(pool=chain).named("l11b_atp8b4_chain_access"),
    Atp8b4Assembly(catalytic=chain, partner=free_cdc50b,
                   assembled=er).named("l11b_atp8b4_cdc50b_assembly"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l11b_atp8b4_cdc50b_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=active).named("l11b_atp8b4_cdc50b_delivery"),
    synthesis(chain, 0 * U / T, source=(
        "Optional folded ATP8B4 chain. Zero by default, which also makes this "
        "whole route silent: no translation of it exists to reuse, no "
        "abundance accompanied the complex, and the CDC50B pairing itself is "
        "contested by PMID 20947505.")),
    degradation(chain, 0.2 / T, source=(
        "Assume a 5 T orphan lifetime for the unpaired chain, half the 10 T "
        "pump lifetime, following the orphan convention of l11_cdc50b. PMID "
        "20947505 supports instability without a CDC50 partner but gives no "
        "half-life.")),
    degradation(active, 0.1 / T, source=(
        "Borrow the 10 T surface pump lifetime of l05_atp8b2. The beta "
        "subunit is retired with the pump; no chain is recovered.")),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
