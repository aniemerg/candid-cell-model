"""Q99661 with PMID 21820309. Return Aurora-marked MCAK to the cohort
that can bind KIF18B, so the KIF2C pulse rather than the Aurora flux
sets the ceiling on the astral depolymerizing complex.

PMID 21820309 reports a KIF18B:MCAK complex whose interaction is reduced
after MCAK phosphorylation by Aurora kinases. l01_kif18b already builds
the complex on an EB1-docked KIF18B and l01_kif2c already marks mobile
MCAK with the chromosomal Aurora B cohort, approximating high inhibition
by excluding marked motor from new KIF18B encounters and holding "one
representative ATP-derived phosphate until later reset". That reset was
never written, so mitotic_kif2c_aurora_mark is an absorbing state: every
marked motor leaves the balance permanently, the stored phosphate is
never returned, and the active complex decays toward zero under any
Aurora B input regardless of how much MCAK the cell supplies. Add the
missing opposing step.

Which contact this governs: the mark is read here as acting on the
direct KIF18B-MCAK binding that PMID 21820309 measures, not on shared
plus-end membership. EB1 supplies that membership through the ordered
docking step in l01_kif18b, and the reset leaves it untouched: it
changes only how much unmarked MCAK is available to pair with an
already tip-docked KIF18B, and so how much lattice the complex removes.
Implemented here, not run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_kif18b import partner
from runs.contributions.l01_kif2c import marked
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MarkReset(Component):
    source = (
        "The phosphatase that reverses the Aurora mark on MCAK is not "
        "identified by the supplied record. Borrowed: the free PPP1CA pool "
        "this cell already supplies as the Aurora-opposing activity at "
        "mitotic structures, used the same way in l12_knl1_pp1 "
        "(PMID 30100357), with its unit encounter and 2 T residence. PP1 "
        "holoenzymes need a targeting subunit, which is not resolved here, "
        "so the catalytic pool stands for the whole holoenzyme and the "
        "encounter rate absorbs the targeting step. Assumed: completion at "
        "1/T once bound, the tip-release and cap-removal scale used "
        "elsewhere in this cell, which absorbs the unmeasured kcat and "
        "makes about two thirds of encounters productive. Measured context: "
        "PMID 35579278 EV2 Tab3 row 8438 gives KIF2C 2012 copies per cell "
        "as the median of three primary human hepatocyte estimates "
        "(2012, 842, 3420), about fifteenfold below KIF2A (30555) in the "
        "same samples by the same proteomic ruler; KIF18B has no estimate "
        "in that table, which is unknown rather than zero. Hepatocytes are "
        "not mitotic and the totals cover all compartments and bound "
        "forms, so they do not set the mitotic U here. They do say the "
        "MCAK cohort is small next to the other kinesin-13, which is what "
        "makes a one-way mark costly. One phosphate per reset returns to "
        "the shared cytosolic pool, closing the accounting l01_kif2c left "
        "open. The enzyme is released intact. Retirement of the free MCAK "
        "cohort stays with l01_kif18b; the marked pool carries no loss of "
        "its own, so the reset returns the whole marked cohort."
    )
    enzyme: Stock = reads_amount(U)
    phospho: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on * phospho * enzyme,
                 per_cycle=[move(1, phospho, held), spend(1, enzyme)])
    leave = cycle(rate=off * held, per_cycle=[move(1, held, phospho), form(1, enzyme)])
    reset = cycle(rate=completion * held,
                  per_cycle=[move(1, held, free), form(1, enzyme), form(1, pi)],
                  publish_extent=True)


held = cell.stock(cytosol, "ppp1ca_kif2c_aurora_mark", U)
parts: tuple[Component, ...] = (
    MarkReset(enzyme=ppp1ca, phospho=marked, held=held, free=partner,
              pi=phosphate_c).named("l01b_kif2c_mark_reset"),
)
# The enzyme-substrate state holds one MCAK, one PPP1CA and the stored
# phosphate, so each partner's balance is unchanged while bound. Compare
# the active EB1:KIF18B:KIF2C complex and the soluble tubulin it returns
# at a matched KIF2C pulse with the reset on and off: with it, chromosomal
# Aurora B sets the marked fraction at balance, and the supplied KIF2C
# and KIF18B pulses set the ceiling; without it, Aurora B alone drains
# the cohort. PPP1CA is shared with the KNL1 and SHOC2 routes under the
# existing allocation in l07_shoc2.
start: dict[Stock, Quantity] = {held: 0 * U}
