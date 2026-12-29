"""Which CEP120-held site is limiting, and what its release lets the wall add.

Q8N960 (CEP120), at the centrosome by direct assay (PMID 21399614) and
involved in positive regulation of centriole elongation by mutant
phenotype (PMID 27185865), with a function lead placing it in the
microtubule-dependent coupling of nucleus and centrosome. The
elongation role is the one with a molecular route into this cell: the
site CEP120 acts on is the CPAP-bearing wall end, and CPAP is the
partner through which it works.

The limiting site, and where it already is. l01_cenpj builds that end:
a CPAP-bearing precursor missing one tracer dimer captures a soluble
tubulin heterodimer, then transfers it into the existing wall and
releases one phosphate, and that module is careful to call this a
final tracer addition rather than a wall length estimate. The
precursor is the limiting site, and until now the only thing competing
for it was the bare capture. This module adds the contact the record
supports: CEP120 binds that precursor, and a precursor carrying
CEP120 takes its dimer faster than a bare one, which is how a positive
regulator of elongation shows up in a route that counts additions.
CEP120 is released as the dimer is taken, so it is catalytic and a
small amount can serve many ends, and the state it occupies is one
fewer end available to the bare route while it lasts.

The magnitude is illustrative. The record is a mutant phenotype, with
no rate and no fold change, so the CEP120-bound end is given twice the
bare capture rate as a sensitivity case only, the same framing
l01_nme7 uses for its own gain. Setting it back to the bare value
makes the contact inert and is the control that separates binding from
acceleration; a run that wants the mutant sets CEP120 to zero instead.

What another component sees. Every added tracer dimer leaves the
shared soluble tubulin pool of l06_ift74 that every polymerizing route
in the cell draws on, and each completion releases one phosphate to
the cytosolic pool, so faster elongation is paid for in the same
currency as everything else. The completed wall is what l01_cep135
holds and what the CEP350 route of l12_cep350 and the IFT74 loading
comparison of l01_cenpj read, so those see the difference. Holding an
end also delays the bare capture on it, which is the release half of
the question: when CEP120 falls, the ends return to the slower route
rather than disappearing.

What is not claimed. No wall length, no centriole dimension and no
number of additions per centriole: this route counts one tracer dimer,
as its owner says. The nucleus-centrosome coupling of the function
lead is left out, since this cell has no nuclear-centrosomal distance
to change, and the TUBD1 and TUBE1 contacts reported for CEP120
elsewhere are outside this record and have no pools here. The contact
is with the CPAP-bearing end as a whole rather than with a mapped
surface on CPAP, which the record does not resolve.

Units and provenance. Measured: the centrosomal localization (PMID
21399614, direct assay) and the positive regulation of centriole
elongation (PMID 27185865, mutant phenotype). Borrowed: the 1/(U T)
binding and 0.5/T escape of the l01_cenpj CPAP capture, reused for
both the CEP120 contact and the accelerated capture, so the two routes
to the same end differ only by the gain, and a revision there reaches
both; two uses per T for a shared pool from l09_turnover, including
the policy this change adds to the precursor in l01_cenpj; a 10 T
lifetime for free CEP120, the scale this cell gives free centrosomal
factors. Assumed: one CEP120 per end, release as the dimer is taken,
and the twofold gain.

Illustrative comparison, not a prediction. With the CPAP precursor and
soluble dimer pulse of l01_cenpj, give CEP120 at 0, 0.5 and 1 U and
compare occupied ends, captured dimers, completed wall, free soluble
tubulin and phosphate released; the zero case stands for the mutant.
Then set the gain to one to separate the contact from the
acceleration. Implemented and parse-checked only; not exercised in any
run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cenpj import bound, precursor
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ElongationContact(Component):
    source = (
        "PMID 27185865 gives positive regulation of centriole "
        "elongation by CEP120, working through CPAP, with no rate, "
        "affinity or stoichiometry. Assume one CEP120 per CPAP-bearing "
        "end and borrow the 1/(U T) binding and 0.5/T escape of the "
        "l01_cenpj capture for the contact. The occupied end takes its "
        "dimer at twice the bare rate, an illustrative gain only, and "
        "releases CEP120 as it does, so CEP120 is catalytic and the "
        "product is the same captured state the bare route makes. No "
        "wall length is implied: this counts one tracer dimer, as its "
        "owner states."
    )
    factor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    gain = parameter(2, nonnegative=True)
    dock = cycle(rate=binding * factor * site,
                 per_cycle=[spend(1, factor), move(1, site, occupied)], publish_extent=True)
    leave = cycle(rate=off * occupied,
                  per_cycle=[move(1, occupied, site), form(1, factor)])
    capture = cycle(rate=gain * binding * occupied * dimer,
                    per_cycle=[move(1, occupied, captured), spend(1, dimer), form(1, factor)],
                    publish_extent=True)


factor = cell.stock(cytosol, "available_cep120", U)
occupied = cell.stock(cytosol, "cep120_cenpj_wall_end", U)
states = (factor, occupied)
parts: tuple[Component, ...] = (
    # CEP120 is claimed by the contact and by its own loss, and the occupied
    # end by its release and by the accelerated capture, so each takes the one
    # policy of this file. The CPAP precursor keeps the policy this change
    # adds to l01_cenpj, the captured state and the soluble dimers keep theirs
    # with l01_cenpj and l06_ift74, and none gains a second supply or loss.
    Access(pool=factor).named("l12b_available_cep120_access"),
    Access(pool=occupied).named("l12b_cep120_wall_end_access"),
    ElongationContact(factor=factor, site=precursor, occupied=occupied, dimer=soluble,
                      captured=bound).named("l12b_cep120_elongation_contact"),
    synthesis(factor, 0 * U / T,
              source="No CEP120 translation in the cell yet. Optional centrosomal cohort; zero "
                     "unless a run supplies it, so existing cases are unchanged."),
    degradation(factor, 0.1 / T,
                source="No measured CEP120 half-life. Borrow the 10 T lifetime this cell gives "
                       "free centrosomal factors. Occupied ends are not retired through this "
                       "state, so the loss applies to the free cohort only."),
)
# Count one CPAP-bearing end across the bare precursor, this occupied state
# and the captured state of l01_cenpj, one CEP120 across its free pool and the
# occupied state, and one tubulin heterodimer taken from the shared soluble
# pool per capture.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
