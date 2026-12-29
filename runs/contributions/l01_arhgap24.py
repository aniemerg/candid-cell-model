"""Q8N264 ARHGAP24 (FilGAP). The limiting thing is the anchored form:
only a filamin-bound GAP is counted here as working, so the amount of
filamin A crosslink sets how much of a supplied ARHGAP24 pool acts,
and each anchored GAP returns Rac1-GTP to the GDP pool that l12_kalrn
owns. What changes downstream is everything the active switch drives:
PAK3 activation and the PAK-dependent branches, the TIAM1 and
syndecan-1 exchange routes that reload it (l01_tiam1, l01_tiam1_sdc1),
and the SRGAP2 and ARMUS resets that compete for the same GTP-bound
pool (l05_srgap2_rac, l11_armus).

Evidence and reading. The entry's function lead is the Rho
GTPase-activating protein activity in cell polarity and cytoskeletal
organization. Borrowed, not measured here: that this GAP is anchored
by filamin A and acts on Rac1, which is the documented FilGAP
behavior and the reason for the name. No rate comes from the record.

Mechanism and limits. The filamin A dimer with two actins is read,
not consumed: FilGAP binds a repeat of the crosslinker without
breaking the crosslink, and consuming it here would take actin
crosslinks out of l01_flna's accounting. Anchoring therefore
saturates in that pool with a synthetic 1 U half scale, so the
anchored fraction rises with filamin and tops out, and the pool's own
balance is untouched. The GAP is retained through hydrolysis, as the
other GAP routes in this cell retain theirs, and water is buffered.
Not modeled: the ROCK phosphorylation that releases FilGAP from
filamin under tension, and any RhoA-directed activity. Both are
unknowns and not zeros. Optional cohort, empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_flna import bridge
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_armus import rac
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FilaminAnchoredGap(Component):
    source = (
        "Borrowed FilGAP behavior, no rate in the record. Assumed: "
        "1/T anchoring at saturating filamin with a 1 U half scale, "
        "0.5/T release, and 1/(U T) hydrolysis on the anchored form, "
        "the scale l05_srgap2_rac and l12_acap2 use for their own "
        "GAP steps, so the three resets of this switch are "
        "comparable at unit inputs. The crosslink is read only."
    )
    free: Stock = reads_amount(U)
    crosslink: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    anchoring = parameter(1 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    dock = flow(source=free, target=anchored,
                rate=anchoring * free * crosslink / (half + crosslink))
    undock = flow(source=anchored, target=free, rate=release * anchored)
    hydrolyze = cycle(rate=turnover * anchored * active,
                      per_cycle=[move(1, active, spent), form(1, pi)], publish_extent=True)


# Owned here: free and filamin-anchored ARHGAP24. The filamin A dimer
# keeps its owner, l01_flna, and is read without being spent. Rac1-GTP
# keeps its owner and its one policy (the switches share of l01_pak3),
# under which this hydrolysis competes with the other resets and with
# effector loading. Rac1-GDP and phosphate are only added to. Both of
# my stocks have two routes out, so each carries a policy.
free = cell.stock(cytosol, "available_arhgap24", U)
anchored = cell.stock(cytosol, "flna_anchored_arhgap24", U)
parts: tuple[Component, ...] = (
    FilaminAnchoredGap(free=free, crosslink=bridge, anchored=anchored, active=rac,
                       spent=inactive, pi=phosphate_c).named("l01_filgap_rac_reset"),
    Access(pool=free).named("l01_available_arhgap24_access"),
    Access(pool=anchored).named("l01_flna_anchored_arhgap24_access"),
    synthesis(free, 0 * U / T, source=(
        "Optional ARHGAP24 pulse, off by default. No Translation makes it yet. "
        "The amount is unknown and not zero."
    )),
    degradation(free, 0.05 / T, source=(
        "Assume a 20 T free lifetime, as for the other optional GAP cohorts. "
        "The only loss. An anchored GAP is protected."
    )),
)
start: dict[Stock, Quantity] = {free: 0 * U, anchored: 0 * U}
