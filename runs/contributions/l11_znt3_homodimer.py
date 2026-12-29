"""Two unpaired ZnT3 make a homodimer that competes with the ZnT3:ZnT10 pair.

CPX-8426 (Complex Portal, human, ECO:0000353) is the ZNT3 proton-coupled
zinc antiporter homodimer, SLC30A3 Q99726(2). Its references PMID 19521526,
33485965 and 21548772 come from the packet; of those, PMID 33485965 is the
review of ZnT dimers as Zn2+/H+ exchangers that l09_znt3_znt10 and l08_zinc
already stand on, and the other two are read as data here.

What the cell already has. l11_znt3 runs a ZnT3-positive synaptic vesicle
cohort whose active transporter arrives by an optional pulse, with the
dimer assembly implicit, and l09_znt3_znt10 declares an optional unpaired
endolysosomal ZnT3 protomer pool and pairs it with ZnT10. So the protomer
exists and the heterodimer is built, but the homodimer this complex names
was not. It is built here from that same protomer pool, on the same
endolysosomal membrane, which is where l09_znt3_znt10 places these
protomers while noting the compartment is not resolved. The vesicular
cohort of l11_znt3 keeps its own supply and is not fed from here, so that
pool keeps one owner.

Which ion redistributes across which membrane. One Zn2+ moves from the
exchangeable cytosolic pool into the lysosomal zinc store for two lumenal
protons released to the cytosolic side, across the lysosomal membrane, by
the l08_zinc antiport law on the assembled dimer. The dimer is the carrier
and is retained; two protomers are spent once, at assembly.

What other routes see the change. Three things, and the first is new with
this complex. One, the unpaired ZnT3 protomers are now contested: every
pair that homodimerizes is a pair that cannot form a ZnT3:ZnT10 carrier in
l09_znt3_znt10, and that pool carries the single allocation policy
published there. Two, cytosolic exchangeable zinc falls, which ZnT4:ZnT10
and the ZnT4 homodimer in l11_znt4, vesicular ZnT3 in l11_znt3, ZnT2 and
the ZNF658 sensor of l05_znf658 all read. Three, lysosomal acid falls and
the displaced protons raise the reserve V-ATPase demand for ATP in
l08_zinc, as the heterodimer does.

Silent without the protomer pulse, like the heterodimer it competes with:
unpaired_znt3 rests at 0 U with an optional input, so the default cell is
unchanged.

Suggested comparison, not run here: at a fixed unpaired ZnT3 pulse vary
unpaired ZnT10 and follow homodimer against heterodimer, stored lysosomal
zinc and reserve ATP use. With no ZnT10 the protomers all homodimerize,
which is the limit this complex describes.

Counts. Two ZnT3 per homodimer, counted in the ZnT3 balance as the
heterodimer counts its one; one Zn2+ and two protons per transport, the
stoichiometry l08_zinc takes from the ZnT2 vesicle model.

Values. Measured: the subunit count and the physical interaction evidence
of CPX-8426; no flux, affinity or dimerization constant for this homodimer
was found, and the zinc flux of a named ZnT dimer stays the hypothesis
l08_zinc and l09_znt3_znt10 both flag. Borrowed: 0.25/(U T) pairing on the
square of the protomer pool, the value and form l11_znt4 uses for its own
homodimer, chosen over the 0.5/(U T) of the heterodimer pairing because
each event there spends one subunit from each of two pools and here two
from one; the low-load antiport law of l08_zinc, linear in carrier, zinc
and lumenal acid, and its 10 T carrier lifetime. Assumed: irreversible
pairing and only the dimer transporting, as l09_znt3_znt10 and l11_znt4
assume; the endolysosomal placement follows the protomer pool rather than
a resolved compartment for this complex; no preference between homo- and
heterodimerization is implied beyond these two borrowed rates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l08_zinc as z
from runs.contributions.l09_znt3_znt10 import znt3
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HomodimerPairing(Component):
    source = (
        "CPX-8426 SLC30A3(2) with the ZnT dimer review PMID 33485965. "
        "Borrow the l11_znt4 homodimer form and rate, 0.25/(U T) on the "
        "square of the protomer pool, an initial subunit depletion time "
        "of one T for a 2 U pulse. Irreversible, and only the dimer "
        "transports. The protomer pool keeps the single access policy "
        "published with it in l09_znt3_znt10, so none is added here."
    )
    subunits: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=pairing * subunits * subunits,
        per_cycle=[spend(2, subunits), form(1, active)],
        publish_extent=True,
    )


class HomodimerAntiport(z.ZincAntiport):
    source = (
        "CPX-8426. Borrow the l08_zinc law and value, low-load flux "
        "linear in carrier, zinc and lumenal acid at 0.5/(U U T), with "
        "2 H+ per Zn2+ from the ZnT2 vesicle model "
        "(doi:10.1371/journal.pcbi.1006882). Forward net flux only."
    )


dimer = cell.stock(z.lysosome, "active_znt3_homodimer", U)
parts: tuple[Component, ...] = (
    HomodimerPairing(subunits=znt3, active=dimer).named("l11_znt3_homodimer_pairing"),
    HomodimerAntiport(carrier=dimer, mobile=z.mobile, stored=z.stored, acid=z.acid,
                      displaced=z.displaced).named("l11_znt3_homodimer_exchange"),
    degradation(dimer, 0.1 / T, source="Borrow the 10 T carrier lifetime of l08_zinc."),
)
start: dict[Stock, Quantity] = {dimer: 0 * U}
