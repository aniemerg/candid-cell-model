"""Q86UF1 TSPAN33. Escort pro-ADAM10 out of the ER and hold it at the surface.

PMID 23091066 (Dornier et al. 2012, J Cell Biol; human cells and
Drosophila): the six human TspanC8 tetraspanins, TSPAN33 among them,
interact directly with ADAM10 and regulate its exit from the ER, four
of them raise surface ADAM10, and TSPAN5 and TSPAN14 enhance
ligand-induced Notch1 signaling. PMID 26686862 (Jouannet et al. 2016,
Cell Mol Life Sci): TSPAN5, TSPAN14, TSPAN15 and TSPAN33 all raise
surface ADAM10 but differ in Notch activation and substrate cleavage.
Prodomain removal accompanying ER exit is from the parallel TspanC8
report (Haining et al. 2012, J Biol Chem 287:39753) as recalled.

l11_tspan5, l11_tspan14 and l11_tspan15 partition surface ADAM10 after
maturation, and l05_mir449 supplies that surface pool as one effective
rate. Resolve the earlier client step for an added ER cohort. One ER
TSPAN33 takes one pro-ADAM10. Only the pair uses shared COPII capacity
(l11_copii), with prodomain removal pooled into Golgi dispatch. At the
surface the pair exchanges with the shared free ADAM10 pool of
l05_mir449 and with free surface TSPAN33.

Two things reach other mechanisms. Free surface ADAM10 rises only as
fast as TSPAN33 escorts the precursor, since unescorted pro-ADAM10
stays in the ER and is lost there. ADAM10 held by TSPAN33 is not
counted by NOTCH1 S2 cleavage, which reads the free pool, and competes
with the other three tetraspanins for it. That exclusion is the limiting
assumption l11_tspan15 makes for its held enzyme, not a measured one.
No substrate is assigned to the TSPAN33-held enzyme. The pore-complex annotation concerns a
bacterial toxin and is outside scope.

All inputs are zero by default. For an escort-limited comparison set
the l05_mir449 effective supply to zero and vary ER TSPAN33 at a
matched pro-ADAM10 pulse. One TSPAN33 and one ADAM10 are counted in
every paired state from ER to surface.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProteaseEscort(Component):
    source = (
        "PMID 23091066 for ER binding and escort, with no kinetics. "
        "Assumed: irreversible 1/(U T) pairing in the ER, and at the "
        "surface the 1/(U T) capture and 0.5/T release that l11_tspan15 "
        "uses, so the four tetraspanins differ by supply and route alone."
    )
    chaperone: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    escort = cycle(rate=pairing * chaperone * client,
                   per_cycle=[spend(1, chaperone), spend(1, client), form(1, pair)],
                   publish_extent=True)
    detach = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, protease), form(1, partner)],
                   publish_extent=True)
    capture = cycle(rate=binding * partner * protease,
                    per_cycle=[spend(1, partner), spend(1, protease), form(1, held)])


client, chaperone, pair, loaded, outbound, golgi, held, partner = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_pro_adam10", "er_tspan33", "er_tspan33_pro_adam10", "copii_tspan33_pro_adam10",
        "outbound_tspan33_pro_adam10", "golgi_tspan33_adam10", "surface_tspan33_adam10",
        "surface_tspan33",
    )
)
parts: tuple[Component, ...] = (
    ProteaseEscort(chaperone=chaperone, client=client, pair=pair, held=held,
                   protease=adam10, partner=partner).named("l06_tspan33_adam10_escort"),
    coat.Budding(cargo=pair, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l06_tspan33_adam10_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=held).named("l06_tspan33_adam10_delivery"),
    synthesis(client, 0 * U / T, source="Optional ER pro-ADAM10 cohort beside the l05_mir449 effective supply."),
    synthesis(chaperone, 0 * U / T, source="Optional ER TSPAN33 input, for example erythroid or B cell."),
    degradation(client, 0.1 / T, source="Assumed 10 T ER lifetime of unescorted pro-ADAM10, retained and lost."),
    degradation(chaperone, 0.05 / T, source="Borrow the 20 T free lifetime used for TSPAN15."),
    degradation(partner, 0.05 / T, source="Borrow the 20 T free surface lifetime used for TSPAN15."),
    Access(pool=client).named("l06_er_pro_adam10_access"),
    Access(pool=chaperone).named("l06_er_tspan33_access"),
    Access(pool=partner).named("l06_surface_tspan33_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
