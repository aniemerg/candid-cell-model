"""The cytoplasmic leg of MAPK6/MAPK4 traffic carries MK5 out with it:
nuclear complex formation, CRM1 export, and release of the substrate
into the cytosolic pool its activators already read.

R-HSA-5687109 (Reactome human release 99, in R-HSA-5687128 MAPK6/MAPK4
signaling) is the BlackBoxEvent moving MAPK4 P31152 and MAPK6 Q16659 to
the cytoplasm, with the same two references as its nuclear counterpart
R-HSA-5687107. The free-kinase half of that return is already
implemented in l11b_mapk46_nuclear, which carries unaccompanied MAPK6 and
MAPK4 out on XPO1; repeating it here would be a second copy of one
mechanism. The distinct step the references actually describe is the
complex.

PMID 16971392 (Aberg et al., J Biol Chem 2006;281:35499-510; HeLa cells
and mouse fibroblasts): binding of ERK4 to MK5 is accompanied by
phosphorylation and activation of MK5, and "complex formation also
results in the relocalization of MK5 from nucleus to cytoplasm". The
same paper recounts the ERK3 result it builds on -- complex formation
between ERK3 and MK5 gives phosphorylation and activation of MK5,
concomitant stabilization of ERK3, and nuclear exclusion of both
proteins -- and adds that ERK4 itself is a stable protein whose
half-life is not modified by the presence or absence of MK5. PMID
12915405 (Julien, Coulombe and Meloche, J Biol Chem 2003;278:42615-24)
supplies the carrier for the exit: CRM1 binds ERK3 in vitro, leptomycin
B gives nuclear accumulation, and over-expressed snurportin 1 competes
ERK3 export away. PMID 18720373 already stands beside l01_mapk6 for MK5
binding and cytoplasmic localisation.

Which source and destination see opposing changes. Nuclear MK5 falls
while the cytosolic `latent_mk5` pool rises, by the amount the complexes
carry; the nuclear MAPK6 and MAPK4 pools of l11b_mapk46_nuclear fall at
the same time, since each exported complex takes one of each out. The
shared CRM1 cycle sees the matching opposition: one `available_xpo1` and
one nuclear `ran_gtp` leave for each complex and come back through the
RanBP2 stripping, hydrolysis and recycle steps l08_cby1 owns, against the
PHAX, snurportin 1, MITF, ERF, 60S and tRNA draws on the same two pools.

What uses the delivered cargo. The MK5 released in the cytosol is the
substrate of the two activating components that already exist: the
Erk3Relay relay in l01_mapk6 and the Erk4Relay activate step in
l06_mapk4 both convert `latent_mk5` into the `active_mapkapk5` of
l12_mk5, which marks HSPB1 Ser82 and frees ACTB from the HSPB1 buffer.
So this route does not phosphorylate MK5 itself, even though PMID
16971392 has activation accompany binding: activation has one owner
apiece in the cell already, both acting on the cytosolic pool, and this
step delivers their substrate to them instead of opening a third path to
the same product. The consequence is that nuclear MK5 is inert until a
kinase carries it out, which is the direction the paper's knockdowns show
from the other side. The recycled carrier is XPO1, and the recycled
catalyst is the kinase, which returns to the cytosolic pool PAK3 primes.

Quantities. Measured: none. Borrowed: the 1/(U T) encounter and 2 T
residence used for docking across this cell, the l08_cby1 0.5/T
cytosolic complex lifetime for dissociation after arrival, the
l05_mitf_exit passage and RanBP2 stripping rates reused through MitfExit,
the 0.5/T effective nuclear entry of l11b_mapk46_nuclear, and the ERK3
and ERK4 lifetimes of l01_mapk6 and l06_mapk4. Assumed: the twofold
protection of complexed ERK3, taken from the twofold mitotic
stabilization already assumed in l01_mapk6, since PMID 16971392 reports
stabilization without a half-life; complexed ERK4 keeps its 20 T loss
unchanged, which is that paper's explicit contrast. One kinase and one
MK5 per complex, no stoichiometry being given. Limiting cases: retiring a
complex retires its MK5 with it, as no partial disassembly on degradation
is modeled; and nuclear MK5 enters by an effective flow, since the event
is a BlackBoxEvent and no import receptor is resolved for it here.
Implemented without execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_mapk6 as erk3, l06_mapk4 as erk4, l08_cby1 as pore
from runs.contributions.l05_mitf_exit import MitfExit
from runs.contributions.l09_turnover import Access
from runs.contributions.l11b_mapk46_nuclear import AtypicalMapkEntry, nuclear_erk3, nuclear_erk4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Mk5Entry(AtypicalMapkEntry):
    source = (
        "PMID 16971392 reads MK5 out of the nucleus on complex "
        "formation, so MK5 is nuclear before a kinase binds it, but "
        "neither reference of R-HSA-5687109 resolves how it gets "
        "there. Reuse the effective 0.5/T first-order entry of "
        "l11b_mapk46_nuclear with the import carrier and its Ran debit "
        "absorbed into the coefficient. Only latent MK5 enters: the "
        "active cytosolic pool of l12_mk5 is left where its substrate "
        "is. Replace with a named importin when one is supported."
    )


class Mk5Capture(Component):
    source = (
        "PMID 16971392: ERK4 binding to MK5, and the ERK3:MK5 complex "
        "it recounts, with nuclear exclusion of both partners. PMID "
        "18720373 for MK5 binding and cytoplasmic localisation, as "
        "cited in l01_mapk6. Borrow the 1/(U T) encounter and 2 T "
        "residence used for docking steps across this cell; no "
        "affinity is reported for either pair. One kinase and one MK5 "
        "per complex. The phosphorylation that accompanies binding is "
        "not performed here: Erk3Relay and Erk4Relay own MK5 "
        "activation and act on the cytosolic pool this route fills."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * kinase * substrate,
                 per_cycle=[move(1, kinase, complexed), spend(1, substrate)])
    leave = cycle(rate=off * complexed,
                  per_cycle=[move(1, complexed, kinase), form(1, substrate)])


class ComplexExit(MitfExit):
    source = (
        "PMID 12915405 for the carrier: CRM1 binds ERK3 in vitro, "
        "leptomycin B blocks export and snurportin 1 competes it away. "
        "Reuse the MITF exit scheme unchanged, so one XPO1 and one "
        "nuclear Ran-GTP are held per complex, the ternary can abort "
        "with both returned, and RanBP2 strips the cargo at the "
        "cytoplasmic face, handing XPO1:Ran back to the hydrolysis and "
        "recycle steps l08_cby1 owns. One receptor per complex, with "
        "the export signal unmapped and assumed to be the kinase's."
    )


class ComplexRelease(Component):
    source = (
        "Borrow the l08_cby1 0.5/T cytosolic complex lifetime before "
        "dissociation, with rapid return of both partners. The kinase "
        "goes back to the cytosolic pool PAK3 primes and MK5 to the "
        "latent pool Erk3Relay and Erk4Relay convert, so the catalyst "
        "is retained and the substrate is delivered rather than "
        "consumed. PMID 16971392 does not report a dissociation rate "
        "or whether the complex persists in the cytoplasm; a "
        "persistent cytoplasmic complex would hold both partners out "
        "of those reactions and is the alternative this absorbs."
    )
    arrived: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    release = parameter(0.5 / T, nonnegative=True)
    split = cycle(rate=release * arrived,
                  per_cycle=[move(1, arrived, kinase), form(1, substrate)], publish_extent=True)


# The cytosolic latent MK5 pool is declared in l01_mapk6 and read there and in
# l06_mapk4; this route fills and draws on it without declaring its own.
latent_mk5 = erk3.target
# Each complex state holds one atypical MAPK and one latent MK5; the nuclear
# and in-transit export states also hold one XPO1 and one Ran-GTP.
nuclear_mk5 = cell.stock(nucleus, "nuclear_latent_mk5", U)
erk3_complex, erk3_loaded = (cell.stock(nucleus, name, U) for name in
                             ("nuclear_mapk6_mapkapk5", "xpo1_ran_mapk6_mapkapk5"))
erk4_complex, erk4_loaded = (cell.stock(nucleus, name, U) for name in
                             ("nuclear_erk4_mapkapk5", "xpo1_ran_erk4_mapkapk5"))
erk3_arrived = cell.stock(cytosol, "xpo1_ran_mapk6_mapkapk5", U)
erk4_arrived = cell.stock(cytosol, "xpo1_ran_erk4_mapkapk5", U)
erk3_cytosolic = cell.stock(cytosol, "mapk6_mapkapk5", U)
erk4_cytosolic = cell.stock(cytosol, "erk4_mapkapk5", U)
states = (nuclear_mk5, erk3_complex, erk3_loaded, erk4_complex, erk4_loaded,
          erk3_arrived, erk4_arrived, erk3_cytosolic, erk4_cytosolic)
parts: tuple[Component, ...] = (
    # Both kinases compete for nuclear MK5; export capture and retirement both
    # draw on each nuclear complex. The nuclear kinase pools keep the policies
    # declared with them in l11b_mapk46_nuclear, and the cytosolic latent_mk5
    # pool keeps latent_mk5_access from l06_mapk4.
    Access(pool=nuclear_mk5).named("l11b_nuclear_mk5_access"),
    Access(pool=erk3_complex).named("l11b_mapk6_mk5_access"),
    Access(pool=erk4_complex).named("l11b_erk4_mk5_access"),
    Mk5Entry(outside=latent_mk5, inside=nuclear_mk5).named("l11b_mk5_nuclear_entry"),
    Mk5Capture(kinase=nuclear_erk3, substrate=nuclear_mk5,
               complexed=erk3_complex).named("l11b_mapk6_mk5_capture"),
    Mk5Capture(kinase=nuclear_erk4, substrate=nuclear_mk5,
               complexed=erk4_complex).named("l11b_erk4_mk5_capture"),
    ComplexExit(cargo=erk3_complex, receptor=pore.xpo1, ran=pore.ran_gtp, bound=erk3_loaded,
                arrived=erk3_arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
                outside=erk3_cytosolic).named("l11b_mapk6_mk5_export"),
    ComplexExit(cargo=erk4_complex, receptor=pore.xpo1, ran=pore.ran_gtp, bound=erk4_loaded,
                arrived=erk4_arrived, ranbp2=pore.ranbp2, stripped=pore.stripped,
                outside=erk4_cytosolic).named("l11b_erk4_mk5_export"),
    ComplexRelease(arrived=erk3_cytosolic, kinase=erk3.latent,
                   substrate=latent_mk5).named("l11b_mapk6_mk5_release"),
    ComplexRelease(arrived=erk4_cytosolic, kinase=erk4.latent,
                   substrate=latent_mk5).named("l11b_erk4_mk5_release"),
    degradation(erk3_complex, 0.05 / T, source=(
        "PMID 16971392 reports concomitant stabilization of ERK3 on complex "
        "formation with MK5 but gives no half-life. Assume the same twofold "
        "protection l01_mapk6 already assumes for mitotic stabilization, so "
        "0.05/T against the 0.1/T free MAPK6 loss. Retiring the complex "
        "retires one MK5 with it; no partial disassembly is modeled.")),
    degradation(erk4_complex, 0.05 / T, source=(
        "PMID 16971392 states ERK4 is a stable protein whose half-life is "
        "not modified by the presence or absence of MK5, so keep the 20 T "
        "l06_mapk4 residence unchanged in complex. The contrast with the "
        "ERK3 complex above is the paper's, not an assumption.")),
)
# Empty by default: nothing enters until the conditional MAPK6, MAPK4 and MK5
# pulses that l01_mapk6, l06_mapk4 and l12_mk5 own are supplied.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
