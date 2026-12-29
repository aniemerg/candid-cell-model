"""R-HSA-171106. Endosomal acid opens the LDLR:LDL pair.

Every LDL route in the cell lumps release into entry. This resolves
it for the recycled cohort of l08_ldl_recycled, whose pair now
arrives in the endosome still joined. PMID 12459547 (receptor
ectodomain crystallized at pH 5.3): ligand is let go below pH 6,
when the binding repeats fold onto the receptor's own beta-propeller
in place of the lipoprotein. PMID 3494949: a receptor without the
EGF precursor homology region cannot release at acid pH, is not
recycled efficiently and is degraded rapidly after it binds ligand.
PMID 6263497 (human fibroblasts): with monensin dissipating the
gradient, receptors stay inside, more of them with LDL present.

The regulator is lumen acid, read from the recycling-endosome
protons that l09_atp6v0e1 pumps and that NHE6, NHE9, ClC-5, FOLR1
and transferrin iron release draw. Release sends the particle to
endosomal native LDL for the lysosomal routes and the empty
receptor to the recycling pool that Commander returns to the
surface. A pair that has not opened is slowly carried on with its
particle and the receptor is lost, so low acid costs receptors on
each round and leaves fewer at the surface for LDL, remnants and
PCSK9. At equal outside LDL vary the endosomal pump and compare
delivered particles, recycling receptor and receptor lost.

Counts: one particle and one receptor per pair. Release returns
both. The loss step delivers the particle and removes the receptor.
Protons are read and not drawn: the sensor histidines take up a
few per receptor and give them back at the surface, small against
pump flux. That absorbs a per-round proton export.

Measured: acid-dependent release and the fate of receptors that
cannot release. Assumed: the neutral lumen keeps the 0.5/T surface
off rate of l08_ldl_recycled with rebinding in the lumen ignored,
saturating acid adds 5/T, half effect at 1 U as in l08_folr1 and
l11_ap2m1 with no pH inferred, and unopened pairs are lost at
0.05/T. The mutant fate is transferred to a wild-type pair that has
not yet opened. Implemented without execution, illustrative U,T
scale. Other LDL routes still lump release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_galnt11 import delivered
from runs.contributions.l08_ldl_recycled import inside
from runs.contributions.l08_ldlr import internal
from runs.contributions.l11_nhe6 import protons


class AcidRelease(Component):
    source = (
        "P01130. PMID 12459547 for release below pH 6, PMID 3494949 "
        "for loss of receptors that cannot release. Rates assumed: "
        "0.5/T at neutral lumen, 5/T more at saturating acid, 1 U "
        "acid midpoint, 0.05/T loss of the unopened pair. Acid is a "
        "read regulator. Its policy stays in l11_nhe9."
    )
    pair: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    neutral = parameter(0.5 / T, nonnegative=True)
    acidic = parameter(5 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    loss = parameter(0.05 / T, nonnegative=True)
    # half stays positive, so the divisor is never zero.
    release = cycle(rate=(neutral + acidic * acid / (half + acid)) * pair,
                    per_cycle=[move(1, pair, receptor), form(1, particle)],
                    publish_extent=True)
    forfeit = cycle(rate=loss * pair,
                    per_cycle=[spend(1, pair), form(1, particle)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    AcidRelease(pair=inside, acid=protons, receptor=internal,
                particle=delivered).named("l08b_ldlr_ldl_acid_release"),
)
start: dict[Stock, Quantity] = {}
