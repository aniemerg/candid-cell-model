"""The KIF15 dimer as what it is here: the intermediate between free
chains and the tetramer this cell's motor already is.

R-HSA-984823 (Reactome human release 99, in R-HSA-6811434
COPI-dependent Golgi-to-ER retrograde traffic) is the KIF15 dimer in the
cytosol, KIF15 Q9NS87. The cell already has the motor: l12_kif15 runs
single-track binding, spindle bridging and the TPX2 brake, and counts
"four KIF15 chains in each motor state" on the strength of PMID 24668168,
a reconstitution with full-length human protein, where the motor is a
tetramer rather than a dimer. Its assembled pool `kif15_tetramer` is
supplied as a conditional pulse, so nothing said what it is built from.

Resolving the multiplicity, and the conflict in it. Reactome names a
dimer; l12_kif15 uses a tetramer on later and more direct evidence. Rather
than pick one, this change makes the dimer the step between them: two
chains form the coiled-coil homodimer, and two dimers form the tetramer
that the existing motor states count. Four chains per motor, which is
exactly the number l12_kif15 already carries, so no balance changes and
the Reactome species becomes a real intermediate instead of a competing
claim about the functional unit. The dimer is where the two readings meet
and the note is here so a reader does not take this file as evidence that
the motor is a dimer.

Which process needs the assembled form. Bipolar spindle assembly, through
machinery already present. PMID 19818618 (Tanenbaum et al., Curr Biol
2009;19:1703-11) shows Kif15 cooperates with Eg5 to promote bipolar
spindle assembly, and PMID 19818619 (Vanneste et al., Curr Biol
2009;19:1712-7), published alongside it, gives Hklp2's role in
stabilising and maintaining spindle bipolarity. In this cell that is the
Kif15Bridge route of l12_kif15 sliding on the l01_kif11 polymer and
competing with KIF11 for it, and the TPX2 brake that takes TPX2 away from
TACC3 phosphorylation. So assembly here sets how much of that happens, and
a chain that never pairs does none of it.

Reusing the subunit pool. The free chain pool is new and is the only thing
this file declares; the dimer and the tetramer go into pools that already
exist or are declared beside them. The tetramer goes into `kif15_tetramer`
itself, so l12_kif15's conditional pulse of assembled motor should be left
at zero when using this route, or the chain is counted twice -- the same
caution l11_kif18a_dimer gives for its own motor pool, whose pattern this
follows. Nothing here changes what the motor does per step.

Quantities. Measured: nothing usable. Both 2009 papers are depletion and
rescue studies in cells, with no rate at this scale, and no abundance or
half-life accompanied this entry. Borrowed: the 0.25/(U T) pairing of
l11_kif18a_dimer, so the two motor dimerisations in this cell run at the
same scale, and the 20 T free lifetime that l12_kif15 takes from KIF11 for
its assembled pool, applied to the unpaired chain and to the dimer.
Assumed: that pairing and tetramerisation are irreversible, as the KIF18A
route assumes, so nothing comes back apart; and that the dimer itself has
no activity, which is what placing it before the functional tetramer
means. Limiting case: a dimer that never finds a partner is retired rather
than acting as a half-motor, and no intermediate between dimer and
tetramer is resolved. Implemented without execution on an illustrative
U,T scale; silent until the chain is supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_kif15 import free as tetramer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoiledCoilPairing(Component):
    source = (
        "R-HSA-984823, two KIF15 chains in the dimer. Borrow the "
        "0.25/(U T) pairing of l11_kif18a_dimer so the two motor "
        "dimerisations in this cell run at the same scale; no "
        "association rate is reported for either. Identical subunits, "
        "so two are spent for one dimer. Irreversible, as that route "
        "assumes. The dimer has no motor activity of its own here: it "
        "is the step before the tetramer that PMID 24668168 and "
        "l12_kif15 treat as the functional unit."
    )
    subunits: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * subunits * subunits,
                     per_cycle=[spend(2, subunits), form(1, dimer)], publish_extent=True)


class DimerOfDimers(Component):
    source = (
        "PMID 24668168, as cited in l12_kif15: full-length human KIF15 "
        "is a tetramer, and its motor states each hold four chains. Two "
        "dimers make one, so the chain count through this route matches "
        "what that module already counts. Reuse the same 0.25/(U T) "
        "pairing for the second step, since nothing distinguishes the "
        "two associations, and keep it irreversible. The product joins "
        "`kif15_tetramer`, so leave that module's conditional assembled "
        "pulse at zero when using this route."
    )
    dimer: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * dimer * dimer,
                     per_cycle=[spend(2, dimer), form(1, tetramer)], publish_extent=True)


# Two chains per dimer and two dimers per tetramer, so four chains in every
# motor state l12_kif15 counts.
chain, dimer = states = tuple(cell.stock(cytosol, name, U) for name in
                              ("free_kif15_chain", "kif15_dimer"))
parts: tuple[Component, ...] = (
    # Pairing competes with retirement on the chain, and tetramerisation with
    # retirement on the dimer.
    *(Access(pool=pool).named(label) for pool, label in (
        (chain, "l11b_free_kif15_chain_access"), (dimer, "l11b_kif15_dimer_access"),
    )),
    CoiledCoilPairing(subunits=chain, dimer=dimer).named("l11b_kif15_pairing"),
    DimerOfDimers(dimer=dimer, tetramer=tetramer).named("l11b_kif15_tetramerization"),
    synthesis(chain, 0 * U / T, source=(
        "Optional KIF15 chain cohort. Leave the assembled mitotic pulse of "
        "l12_kif15 at zero when using this route, so the chain is not counted "
        "twice, as l11_kif18a_dimer asks for its own motor pool.")),
    degradation(chain, 0.05 / T, source=(
        "Borrow the 20 T free KIF11 lifetime that l12_kif15 uses for the "
        "assembled motor; no measurement for an unpaired chain was found.")),
    degradation(dimer, 0.05 / T, source=(
        "Same 20 T lifetime for the dimer, since nothing distinguishes its "
        "stability from the chain's. Both chains are retired with it.")),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
