"""CLASP2 carries CLIP-115 onto an EB-decorated plus end, which costs
CLASP2 its interface-protection job and costs CLIP-170 an end site.

The step behind the signed edge. The edge establishes nothing, so both
records were read. Measured, Akhmanova 2001 Cell 104:923 (PMID
11290329, motile fibroblasts and transfected cells): the CLASPs were
found as CLIP-115 and CLIP-170 associating proteins, they bind the
CLIPs and microtubules, and they colocalize with the CLIPs at
microtubule distal ends; CLASPs stabilize microtubules in transfected
cells. Measured, Mimori-Kiyosue 2005 J Cell Biol 168:141 (PMID
15631994, HeLa with RNAi): CLASP1 and CLASP2 associate with CLIP-170
and CLIP-115, the middle region of the CLASPs binds EB1 and
microtubules directly, CLASP2's cortical association is
microtubule-independent and needs its C-terminal domain, and both the
EB1-binding and the cortex-binding domains are required for the CLASPs
to promote microtubule stability.

So the physiological step is a CLASP2:CLIP-115 complex that reaches the
plus end through CLASP2's own direct EB contact. That is the sense in
which CLASP2 is positive for CLIP2 here: the association plus the EB
contact is what puts CLIP-115 at the distal end. Neither record gives
the reverse dependence, so no claim is made that CLIP-115 recruits
CLASP2.

What is new. runs.contributions.l01_clasp2 and l12_clasp2 already carry
CLASP2, including its KANK1-dependent cortical term, and
runs.contributions.l12_clip1 carries CLIP-170 on EB3 ends. CLIP2,
CLIP-115, was not in the cell at all, so neither the association nor
its cost to either partner could be seen.

What changes over time: free CLIP-115 is supplied and lost, pairs
reversibly with free CLASP2, and the pair occupies an EB3 end,
reversibly, with occupancy scaled by available lattice.

What another component sees, by stock:

* runs.contributions.l01_clasp2 owns the free CLASP2 pool and spends it
  to protect exposed terminal interfaces, which is how CLASP2 raises
  lattice maturation in runs.contributions.l12_tuba1b. Every CLASP2
  taken into a CLIP-115 complex is one not doing that, so this module
  makes CLASP2's two jobs compete. That file now carries the finite
  share policy its free pool needs, since this is its second consumer.
* runs.contributions.l12_mapre3 owns the EB3 dimer pool and
  runs.contributions.l12_clip1 declares its allocation. The pair
  occupies EB3 ends that CLIP-170 also needs, so more CLIP-115 means
  fewer tip_eb3_clip170 units and, through that module's handoff, less
  dynactin, dynein and BICD2 assembled at ends. That is the downstream
  partner change: not a partner of CLIP-115 itself, which has none in
  this cell, but the dynactin route its paralogue feeds, reached by
  competition for one shared end pool.
* runs.contributions.l06_ift74 owns the microtubule polymer read as the
  lattice term, and l12_mapre1 re-exports it for its own TipCapture. It
  is read here, never spent, exactly as that component does.

Why CLIP-115 is not given the dynactin route. CLIP-115 lacks the
C-terminal region through which CLIP-170 engages p150Glued, so the
pair here is deliberately a dead end for dynactin and acts only by
taking up an end. That is an assumption from domain structure rather
than a measured result in either record, and it is the first thing to
revisit if CLIP-115 turns out to recruit something of its own.

Conditional on the relevant state: nothing runs without a CLIP-115
pulse, free CLASP2 and EB3 ends, all zero or supplied only by a run.
The cortical condition stays where it belongs, on CLASP2's interface
protection in l01_clasp2; no cortex term is put on the CLIP-115
capture, because neither record makes CLIP-115 recruitment
cortex-dependent.

Suggested comparison, once runs are enabled again: at matched CLASP2,
EB3 and polymer, vary CLIP-115 from 0 to 1 U and read the CLASP2:CLIP
pair, occupied ends, CLIP-170 on ends with its dynactin load, the
CLASP2 terminal pair and lattice maturation. Nothing here predicts
microtubule orientation or a leading edge.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_clasp2 import free as clasp2
from runs.contributions.l09_turnover import Access
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l12_mapre3 import eb3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ClipClaspPairing(Component):
    """One CLIP-115 per CLASP2, both returned on release."""

    source = (
        "Measured, PMID 11290329 and PMID 15631994: CLASP2 associates "
        "with CLIP-115. Neither reports an affinity, a stoichiometry or "
        "a residence time, so none is taken. Assumed: 1:1 binding. "
        "Borrowed: the 1/(U T) capture and 0.5/T release of "
        "l01_clasp2.InterfaceProtection, so CLIP-115 and the exposed "
        "terminal interface bid for CLASP2 on equal assumed terms and "
        "any difference comes from supply. Both partners are returned "
        "whole on release."
    )
    clasp: Stock = reads_amount(U)
    clip: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(
        rate=binding * clasp * clip,
        per_cycle=[move(1, clip, pair), spend(1, clasp)],
        publish_extent=True,
    )
    part = cycle(rate=off * pair, per_cycle=[move(1, pair, clip), form(1, clasp)])


class PairEndOccupancy(Component):
    """The pair takes an EB3 end through CLASP2's own EB contact."""

    source = (
        "Measured, PMID 15631994: the middle region of the CLASPs binds "
        "EB1 and microtubules directly, and both that domain and the "
        "cortex-binding domain are needed for the CLASPs to promote "
        "microtubule stability; PMID 11290329 places the CLASPs and the "
        "CLIPs together at distal ends. Borrowed: EB3 standing in for "
        "the end-binding family on this port, the choice "
        "l12_clip1.AlternativeTip already made and justified for "
        "CLIP-170, together with its 1/(U T) capture, 1/T release and "
        "the lattice half-term that reads polymer without consuming it. "
        "So this pair and CLIP-170 differ on the same end pool by "
        "supply alone. Assumed: one end per pair, and that an end "
        "carrying this pair cannot simultaneously carry CLIP-170, the "
        "same spatial exclusion l12_clip1 assumes for its own "
        "alternatives. What that absorbs: the real multiplicity of "
        "EB dimers at a growing end and any shared occupancy."
    )
    end: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    localize = cycle(
        rate=capture * end * pair * lattice / (1 * U + lattice),
        per_cycle=[move(1, end, occupied), spend(1, pair)],
        publish_extent=True,
    )
    depart = cycle(rate=release * occupied, per_cycle=[move(1, occupied, end), form(1, pair)])


# Owned here: CLIP-115 and its two complexes. CLASP2 stays with
# l01_clasp2, which now carries the policy its free pool needs; EB3 with
# l12_mapre3 and the allocation l12_clip1 declares on it; the polymer
# with l06_ift74.
clip2 = cell.stock(cytosol, "available_clip2", U)
pair = cell.stock(cytosol, "clasp2_clip2", U)
occupied = cell.stock(cytosol, "tip_eb3_clasp2_clip2", U)
parts: tuple[Component, ...] = (
    # Three claims fall on free CLIP-115, pairing, its own loss and
    # nothing else, and two on the pair, end capture and its own
    # release, so both get the one ceiling of their owner.
    Access(pool=clip2).named("l02b_available_clip2_access"),
    Access(pool=pair).named("l02b_clasp2_clip2_access"),
    ClipClaspPairing(clasp=clasp2, clip=clip2, pair=pair).named("l02b_clasp2_clip2_pairing"),
    PairEndOccupancy(end=eb3, pair=pair, lattice=polymer,
                     occupied=occupied).named("l02b_clasp2_clip2_end"),
    synthesis(clip2, 0 * U / T,
              source="No CLIP2 translation in the cell yet. Optional cytoplasmic pulse; zero is a "
                     "stated starting condition, not an unknown, and this is the ceiling on the "
                     "whole route, so a run that wants it sets it."),
    degradation(clip2, 0.05 / T,
                source="No measured CLIP2 half-life. Borrow the 20 T free lifetime l01_clasp2 and "
                       "l12_clasp2 use for free plus-end factors. Paired and end-bound CLIP-115 "
                       "is not retired here, matching how those files protect occupied states."),
)
# One CLIP-115 is counted across the free pool, the CLASP2 pair and the
# end-bound state; one CLASP2 in each of the last two, on top of
# whatever l01_clasp2 holds.
start: dict[Stock, Quantity] = {clip2: 0 * U, pair: 0 * U, occupied: 0 * U}
