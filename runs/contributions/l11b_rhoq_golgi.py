"""Give RHOQ-GTP the Golgi-associated vesicle compartment its CAL work
happens in, and let the delivered switch ride back out with the channel.

R-HSA-9018836 (Reactome human release 99, in R-HSA-9013406 RHOQ GTPase
cycle) translocates RHOQ P17081 to the Golgi-associated vesicle
membranes, with RHOQ as both input and output. Its single reference,
PMID 15546864 (Cheng, Wang and Guggino, J Biol Chem 2005;280:3731-9;
CFTR and CAL co-expression in cultured cells), is the same paper the
RHOQ:GOPC:CFTR step in l11_rhoq_gopc already rests on, so the binding and
surface return are present. What was not present is the compartment. That
module read the single `surface_rhoq_gtp` pool of l01_rhoq -- named for
the plasma membrane -- for a reaction the paper places in the juxtanuclear
region, where CAL sits before active TC10 redistributes it. This change
adds the Golgi-associated vesicle pool between them and rewires the
binding step to draw on it.

Which source and destination see opposing changes. `surface_rhoq_gtp`
falls as `golgi_vesicle_rhoq_gtp` rises, reversibly, and the return leg
reverses it: PMID 15546864 reports that TC10Q75L causes a dramatic
redistribution of CAL from the juxtanuclear region to the plasma membrane,
where the two molecules overlap, and concludes that GTP-bound TC10
directs CFTR from the juxtanuclear region into the secretory pathway
toward the plasma membrane and away from CAL-mediated lysosomal
degradation. So the switch goes in at the Golgi face and comes back out
at the surface with its cargo. The delivery step in l11_rhoq_gopc already
returns RHOQ-GTP to `surface_rhoq_gtp`, which is now the other end of
this translocation rather than the same pool it was taken from.

What uses the delivered cargo and the recycled carrier. The Golgi pool is
consumed by the Tc10CalBinding step of l11_rhoq_gopc, which forms the
RHOQ-GTP:GOPC:CFTR complex and competes with STX6 lysosomal sorting for
the same GOPC-held channel, so more translocation means more mature CFTR
back at the surface and more chloride exchange there. The RHOQ-GTP
returned at the surface re-enters the pool l01_rhoq allocates between its
GAP reset and exocyst docking, and through that the BORG and PAR6
partners; translocation therefore takes the switch away from those uses
while it is at the Golgi. Compare surface CFTR, STX6 sorting and exocyst
occupancy at matched RHOQ-GTP as the translocation rate varies.

Quantities. Measured: none. PMID 15546864 is a co-expression and
pulse-chase study with no rates, and its localisation result is
qualitative. PMID 11149925 (Michaelson, Silletti, Murphy, D'Eustachio,
Rush and Philips, J Cell Biol 2001;152:111-26; GFP fusions in live cells)
is used here for two constraints on how RHOQ reaches a membrane at all:
TC10 targeting is not regulated by binding to RhoGDI alpha, unlike RhoA,
Rac1, Rac2 and Cdc42, and inhibiting palmitoylation mislocalises TC10 to
the ER. Worth recording against the event: that live-cell survey put TC10
on plasma membranes and endosomes, and the Golgi and peri-Golgi vesicles
on RhoB instead, so the Golgi-associated vesicle destination Reactome
names rests on the functional CAL compartment of PMID 15546864 rather
than on direct imaging of TC10 there. The pool is named for the event and
should be read as the juxtanuclear CAL compartment. Borrowed: the 1/T
departure and 1/T intrinsic hydrolysis hazards of l01_rhoq, reused for
both legs so the switch's dwell at the Golgi is comparable to its dwell
on the exocyst. Assumed: that the GTP-bound form is the one that
translocates, which follows the paper's requirement for TC10Q75L and is
what the downstream binding needs; the GDP form's distribution is
unresolved and no translocation is written for it. Limiting cases: no
RhoGDI extraction step is added, on PMID 11149925's negative result; no
palmitoylation step is added either, because no ZDHHC enzyme in this cell
is assigned to RHOQ, so the palmitoylation requirement is recorded here
and absorbed into the translocation coefficient rather than modeled.
Implemented without execution on an illustrative U,T scale; silent until
RHOQ-GTP is supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_rhoq import active as surface_rhoq
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RhoqGolgiTranslocation(Component):
    source = (
        "R-HSA-9018836 with PMID 15546864, which places active TC10's "
        "action on CAL in the juxtanuclear region and reports CAL "
        "redistribution to the plasma membrane. Written as a "
        "reversible exchange between the two membrane pools at the "
        "1/T departure hazard l01_rhoq uses for exocyst release, in "
        "both directions, since neither the paper nor the event gives "
        "a residence time or a directional bias. The switch keeps its "
        "GTP throughout: this is a change of compartment, not of "
        "nucleotide state, and the intrinsic hydrolysis that l01_rhoq "
        "owns acts only on the surface pool, so a molecule at the "
        "Golgi is also a molecule the GAP reset cannot reach. That "
        "asymmetry is a consequence of giving hydrolysis one owner, "
        "not a claim that Golgi RHOQ is protected. Palmitoylation, "
        "which PMID 11149925 shows is required for TC10 to reach any "
        "membrane rather than the ER, is absorbed into the "
        "coefficient; no RhoGDI extraction is included, since the same "
        "work found TC10 targeting GDI-independent."
    )
    surface: Stock = reads_amount(U)
    golgi: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    departure = parameter(1 / T, nonnegative=True)
    arrive = cycle(rate=arrival * surface, per_cycle=[move(1, surface, golgi)], publish_extent=True)
    depart = cycle(rate=departure * golgi, per_cycle=[move(1, golgi, surface)], publish_extent=True)


# One RHOQ with its GTP, counted in the same switch balance as the surface pool.
golgi = cell.stock(cytosol, "golgi_vesicle_rhoq_gtp", U)
parts: tuple[Component, ...] = (
    # Return to the surface and GOPC:CFTR capture (l11_rhoq_gopc, two channel
    # forms) all draw on the Golgi pool. The surface pool keeps the switch_access
    # policy declared inside Tc10Tether in l01_rhoq.
    Access(pool=golgi).named("l11b_golgi_rhoq_access"),
    RhoqGolgiTranslocation(surface=surface_rhoq, golgi=golgi).named("l11b_rhoq_golgi_translocation"),
)
start: dict[Stock, Quantity] = {golgi: 0 * U}
