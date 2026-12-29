"""NuMA's tail crosslinks two microtubule dimers on its own, without a
motor and without an end, and both leave the shared polymer pool.

The step behind the signed edge. The edge establishes nothing, so the
record was read. Measured, Haren 2002 J Cell Sci 115:1815 (PMID
11956313, in vitro tubulin binding plus cultured cells expressing the
domain): NuMA binds microtubules independently of dynein and dynactin,
a roughly 100-residue motif in its C-terminal tail binds tubulin
directly in vitro and is required for NuMA to associate with tubulin in
cells, and expressing that domain increases microtubule bundling and
stabilization and gives abnormal spindles with extra asters or multiple
poles. The authors read this as NuMA organizing poles by stably
crosslinking microtubule fibres. The record names no tubulin isotype,
so nothing specific to TUBB4A is claimed here; the shared polymer pool
is used, and the queue's suggested context of negative regulation of
polymerization is not what the record reports, so it is not adopted.

What is new. This cell already has NuMA at CAMSAP2 minus ends holding
one polymer dimer and then loading dynein and dynactin
(runs.contributions.l01_numa_end), at the cortex on GPSM2
(runs.contributions.l12_numa1), on 4.1G sites
(runs.contributions.l12_epb41l2_numa) and holding Astrin
(runs.contributions.l12_numa1_spag5). All of those need either an end,
a cortical site or a partner. The record's point is that the tail needs
none of them: it binds tubulin directly and crosslinks fibres. That
dynein-independent, end-independent crosslink is what is missing, and
it is the only one of NuMA's contacts that takes two lattice dimers
rather than one.

What changes over time: one mitotic NuMA dimer and two microtubule
dimers form a reversible crosslink, and both lattice dimers come back
when it lets go.

What another component sees, by stock:

* runs.contributions.l06_ift74 owns the microtubule polymer and its
  allocation. Two dimers per crosslink leave that pool, so they are not
  available as accessible lattice to the KIF2A depolymerase pair in
  runs.contributions.l12b_kif2a_psrc1, to the shrink flow in l06_ift74
  itself, or to the plus-end and lattice readers that scale with
  polymer, among them the CLASP2 interface protection of l01_clasp2,
  the EB tip routes and the NuMA minus-end contact itself. Being in a
  separate stock is how this cell expresses protection, and here it is
  also what the record means by stabilization: a crosslinked dimer is
  one that cannot be taken off.
* runs.contributions.l12_numa1 owns the mitotic NuMA dimers, with the
  one allocation policy for that pool declared in l01_ccsap. A NuMA
  dimer holding a crosslink is one not at the cortex, not at a minus
  end, not on a 4.1G site and not holding Astrin, so this adds a fifth
  claim on a pool four routes already share.

What this does not resolve. The crosslink is counted as one NuMA and
two lattice dimers, which is the smallest unit that can bundle, but the
record measures neither the number of tubulin contacts the 100-residue
motif makes nor how many dimers a NuMA dimer bridges; what the pair
absorbs is the real fibre-to-fibre geometry, and a bundle of many
protofilaments would scale differently. The abnormal spindles the
record reports on overexpression are not modelled: they are a
consequence of too much crosslinking, which a run can produce by
raising NuMA, but nothing here turns a crosslink count into a pole
number. Borrowed context, not used to set a rate: NuMA half-lives of
21.505 and 23.093 h in non-dividing primary human hepatocytes
(Mathieson 2018, PMID 29449567, Data 2 row 3145), a tissue with no
mitotic spindle. No hours-to-T mapping is set and l12_numa1 keeps
whatever loss the NuMA pool has, so none is added here.

Conditional on the relevant state: the crosslink needs mitotic NuMA
dimers and polymer, both supplied only by a run that wants a mitotic
cohort, so the reference cell is unchanged.

Suggested comparison, once runs are enabled again: at fixed polymer,
vary mitotic NuMA and read crosslinks, free polymer, the NuMA minus-end
and cortical states and the KIF2A shortening flux together, so the cost
of crosslinking to the other NuMA routes and to the depolymerase is
visible. Nothing here predicts spindle pole number or focus.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l12_numa1 import numa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailCrosslink(Component):
    """One NuMA tail bridging two lattice dimers, no motor, no end."""

    source = (
        "Measured, PMID 11956313: a roughly 100-residue motif in the "
        "NuMA C-terminal tail binds tubulin directly in vitro, is "
        "required for tubulin association in cells, and bundles and "
        "stabilizes microtubules when expressed; the binding is "
        "independent of dynein and dynactin. Direction and "
        "independence only; no affinity, no rate and no contact count "
        "is reported, so none is taken. Assumed: one NuMA dimer "
        "bridges two lattice dimers, the smallest unit that can "
        "crosslink, and both are returned whole on release. Borrowed: "
        "1/(U T) encounter and 2 T residence, the scales l01_numa_end "
        "uses for every reversible step of the NuMA minus-end contact, "
        "so the crosslink and the end contact bid for the same NuMA "
        "pool on equal assumed terms and any difference comes from "
        "whether an end or a second dimer is available. The quadratic "
        "lattice term is written with an explicit half, as l01_ska3 "
        "writes its own two-of-a-kind pairing, so two dimers taken "
        "together are not counted twice. No motor, no end site and no "
        "ATP enter: the record's whole point is that none is needed."
    )
    factor: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    bundled: Stock = reads_amount(U)
    encounter = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    crosslink = cycle(
        rate=encounter * factor * lattice * lattice / 2,
        per_cycle=[spend(1, factor), spend(2, lattice), form(1, bundled)],
        publish_extent=True,
    )
    unlink = cycle(
        rate=off * bundled,
        per_cycle=[spend(1, bundled), form(1, factor), form(2, lattice)],
    )


# Owned here: the crosslinked state only. The mitotic NuMA pool stays
# with l12_numa1, with its one allocation policy declared in l01_ccsap,
# and the polymer with l06_ift74 and its own policy. No synthesis or
# degradation is declared: NuMA's supply and loss belong to its pool's
# owner and the other NuMA routes treat engaged states as held rather
# than retired, which this follows. Zero is a stated starting
# condition, not an unknown.
bundled = cell.stock(cytosol, "numa_crosslinked_lattice_pair", U)
parts: tuple[Component, ...] = (
    TailCrosslink(factor=numa, lattice=polymer,
                  bundled=bundled).named("l02b_numa_tail_crosslink"),
)
# One NuMA is counted across the mitotic pool, this crosslink and the
# cortical, minus-end, 4.1G and Astrin states; two polymer dimers in
# each crosslink. The crosslink is spent by one cycle only, its own
# release, so it needs no allocation policy.
start: dict[Stock, Quantity] = {bundled: 0 * U}
