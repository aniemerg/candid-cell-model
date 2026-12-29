"""Palmitoylate ABCA1 on its four cysteines, tetramerise it, and give the
surface transporter a resolved source from the shared palmitoyl-CoA pool.

R-HSA-5682067 (Reactome human release 99, in R-HSA-8963896 HDL assembly)
is the 4xPALM-C-ABCA1 tetramer at the endoplasmic reticulum membrane,
ABCA1 O95477. The cell has the transporter's activity -- l09_abca1 moves
phosphatidylcholine from the inner to the outer leaflet at the surface,
one ATP per lipid, on the cohort ATP8B2 keeps filling -- but that surface
pool is simply supplied at 0.05 U/T with the note "Assume surface delivery
balancing 1 U carrier". There was no ER form, no modification and no
oligomer.

Multiplicity, resolved before coupling to activity. Two numbers, and the
reference gives the first one exactly. PMID 19556522 (Singaraja et al.,
Circ Res 2009;105:138-47) reports that ABCA1 is robustly palmitoylated at
cysteines 3, 23, 1110 and 1111, that abrogating those sites by mutation
reduces ABCA1 at the plasma membrane and reduces its ability to efflux
lipids to apolipoprotein A-I, and that the palmitoyl transferase DHHC8
carries out the modification, with more DHHC8 giving more of it. So four
thioester-linked palmitates per ABCA1 chain, which is what the complex's
name records. The second number, four chains per particle, comes from the
Reactome state itself and not from that paper. Together one assembled
particle holds sixteen palmitates, so sixteen palmitoyl-CoA are spent and
sixteen CoA released per tetramer, counted in the same pools that Hedgehog
palmitoylation draws on.

Which process needs the assembled form. Lipid efflux. The palmitoylation
is what gets ABCA1 to the plasma membrane in the first place, by PMID
19556522, so in this implementation only the palmitoylated, assembled
particle is exported and delivered, and the delivered particle joins the
`surface_active_abca1` cohort that l09_abca1 reads. From there the effect
is already wired: outward PC transfer competes with the inward flipping of
ATP8B2 and ATP10A over the two leaflets, and the outer-leaflet pool is
read or spent by ABCB4, the scramblases and secreted PLA2 as well. So
starving palmitoyl-CoA or the transferase now lowers outer-leaflet PC
supply through a route with material accounting all the way back to
acyl-CoA, rather than through a free parameter.

What the subunit pool is reused from, and what competes. Palmitoyl-CoA is
the `palmitoyl_coa` pool of l03_bbox1, already allocated by its
`cytosolic_acyl_access` policy and already spent by HHAT on Sonic, Indian
and Desert hedgehog; sixteen units per ABCA1 particle is a large single
claim on it, which is the competition this makes visible. CoA returns to
the l01_naa80 pool. Each carrier also holds one unit of the shared COPII
capacity while in transit. The transferase is modelled as an effective ER
DHHC8 activity, read and retained: ZDHHC8 itself is not in this cell,
whose other ZDHHC entries are 4, 7, 13, 15, 17, 18, 19, 21, 22 and 23, so
this pool stands in for it and absorbs its localisation, its own
palmitoylation cycle and any additional transferase acting on these sites.
Replace it with a declared ZDHHC8 when one is added.

Quantities. Measured and used as counts: the four palmitoylation sites of
PMID 19556522. That paper is otherwise qualitative -- reduced surface
localisation and reduced efflux, no rate or site-resolved kinetics -- so
no rate comes from it, and the four sites are modified in one effective
step rather than four, since no order or per-site rate is reported.
Assumed: four chains per particle in a single association step, with no
dimeric intermediate, since none is resolved; the 0.2/T orphan loss this
cell uses for unassembled chains; and the effective transferase amount.
Borrowed: the 1/(U T) transfer with a 1 U donor half-saturation that
l11_hhat uses for HHAT, so the two palmitoylation routes draw on
palmitoyl-CoA on equal terms; the 1/(U U U T) four-partner association
used for the other multi-subunit assemblies in this run; the l11_copii
Budding and post-Golgi dispatch rates; and the 20 T surface lifetime
l09_abca1 assumes. Limiting cases: the effective ER DHHC8 activity
this module declared has since been replaced, as the paragraph above asked:
l08_zdhhc8 declares ZDHHC8 (Q9ULC8) for R-HSA-5682084 with apo and
palmitoylated pools and runs the enzyme's own acylation, so the transfer
step here now discharges four acyl-enzyme thioesters per chain and returns
four apo enzymes instead of spending palmitoyl-CoA directly. The four
palmitoyl-CoA and four CoA per chain are unchanged in total; they are now
counted one step back, in the autoacylation that module owns, and so is
the donor half-saturation. The route is no longer silent on the enzyme
side, only on the chain. Further: palmitoylation is irreversible here,
although PMID 19556522 calls it a dynamically regulated modification and
no acyl-protein thioesterase acts on it in this cell, so the cycle is
one-way and the modification cannot be reversed to release the particle's
palmitates; l09_abca1 keeps its own effective surface supply, which is the
lumped version of this route and should be set to zero when comparing
resolved delivery; and the late-endosomal lipidation route PMID 19556522
also describes is not represented. Implemented without execution on an
illustrative U,T scale; silent until the chain and the transferase are
supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l08_zdhhc8 import apo as zdhhc8, loaded as palmitoyl_zdhhc8
from runs.contributions.l09_abca1 import active as surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis

# Thioester-linked palmitates per ABCA1 chain: Cys-3, Cys-23, Cys-1110 and
# Cys-1111 (PMID 19556522, measured). Chains per particle come from the
# Reactome state R-HSA-5682067, not from that paper.
PALMITATES_PER_CHAIN = 4
CHAINS_PER_PARTICLE = 4


class AbcaPalmitoylation(Component):
    source = (
        "PMID 19556522: ABCA1 is robustly palmitoylated at cysteines 3, "
        "23, 1110 and 1111 by the palmitoyl transferase DHHC8, and "
        "losing those sites reduces both its plasma membrane "
        "localisation and its lipid efflux to apolipoprotein A-I. All "
        "four sites are modified in one effective step, since no order "
        "or per-site rate is reported, spending four loaded enzymes and "
        "returning four apo ones. Borrow the HHAT transfer scale of "
        "l11_hhat, 1/(U T) at unit enzyme. The donor is now the "
        "palmitoyl-ZDHHC8 thioester declared in l08_zdhhc8 for "
        "R-HSA-5682084, not palmitoyl-CoA: that module runs the first "
        "half-reaction and holds the donor half-saturation, so the term "
        "is dropped here instead of applied twice, and this step is "
        "first order in loaded enzyme and in chain, as the second "
        "half-reaction of a ping-pong mechanism is. The enzyme is still "
        "retained, now explicitly, by returning it to the apo pool. "
        "Palmitoyl-CoA is still debited four times per chain and CoA "
        "released four times, one step further back. Irreversible here: no "
        "acyl-protein thioesterase acts on these sites, so the dynamic "
        "regulation the paper describes is one-way in this model."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    modify = cycle(rate=activity * enzyme * chain,
                   per_cycle=[move(1, chain, modified),
                              move(PALMITATES_PER_CHAIN, donor, released)],
                   publish_extent=True)


class AbcaTetramer(Component):
    source = (
        "R-HSA-5682067 gives the assembled state as a tetramer of the "
        "fourfold palmitoylated chain; the chain count is the Reactome "
        "state's, not PMID 19556522's. Assume one association step from "
        "four modified chains at 1/(U U U T), the four-partner scale "
        "used for the other multi-subunit assemblies here, with no "
        "dimeric intermediate, since none is resolved. Irreversible, as "
        "those routes also assume. Each particle holds sixteen "
        "palmitates and only the particle is exported, which is how "
        "the paper's surface-localisation requirement is represented."
    )
    chain: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    association = parameter(1 / (U * U * U * T), nonnegative=True)
    assemble = cycle(rate=association * chain * chain * chain * chain,
                     per_cycle=[spend(CHAINS_PER_PARTICLE, chain), form(1, particle)],
                     publish_extent=True)


# One ABCA1 chain per modified unit with four palmitates; four of each per
# particle and in every state after it, plus one coat slot while in transit.
chain, modified, particle, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_abca1", "er_abca1_tetrapalmitoyl", "er_abca1_tetramer",
        "copii_abca1_tetramer", "outbound_abca1_tetramer", "golgi_abca1_tetramer",
    )
)
parts: tuple[Component, ...] = (
    # Palmitoylation competes with orphan loss on the unmodified chain.
    Access(pool=chain).named("l11b_er_abca1_access"),
    # The loaded enzyme is both the catalyst read here and the palmitate
    # donor consumed: four thioesters are discharged per chain and four apo
    # ZDHHC8 returned. l08_zdhhc8 owns both pools, their starting amounts,
    # their allocation and the palmitoyl-CoA to CoA accounting of loading.
    AbcaPalmitoylation(enzyme=palmitoyl_zdhhc8, chain=chain, donor=palmitoyl_zdhhc8,
                       released=zdhhc8, modified=modified).named("l11b_abca1_palmitoylation"),
    AbcaTetramer(chain=modified, particle=particle).named("l11b_abca1_tetramer"),
    coat.Budding(cargo=particle, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("l11b_abca1_tetramer_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("l11b_abca1_tetramer_delivery"),
    synthesis(chain, 0 * U / T, source=(
        "Optional folded ABCA1 chain. Zero by default: no translation of it "
        "exists to reuse, no abundance accompanied this state, and l09_abca1 "
        "keeps its own effective surface supply as the lumped alternative.")),
    degradation(chain, 0.2 / T, source=(
        "Assume a 5 T orphan lifetime for the unmodified chain, the convention "
        "this cell uses for unassembled subunits. PMID 19556522 shows "
        "unpalmitoylated ABCA1 is mislocalised, not that it is less stable.")),
    # The effective `er_active_zdhhc8` pool this module declared, with its
    # own supply and loss, is gone: l08_zdhhc8 declares ZDHHC8 itself and
    # owns its turnover. PMID 19556522's result that more DHHC8 gives more
    # ABCA1 palmitoylation is now a comparison on that module's abundance.
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
