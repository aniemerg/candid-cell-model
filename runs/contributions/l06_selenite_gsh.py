"""R-HSA-2408500, the selenopersulfide GSSeH condenses with GSH to give
H2Se and GSSG. l10_sephs2 takes reduced selenium to selenophosphate for
selenocysteine synthesis, and from there this cell makes its
selenoproteins, but its `endogenous_reduced_selenium` pool had no
producer: it was a finite cohort starting at zero. This is the route
that fills it, so the whole selenoprotein arm can be driven from
selenite rather than from a supplied pool.

What limits the step: cytosolic GSH, shared with the conjugating,
peroxidase and glyoxalase routes of this cell, which now has a single
allocation in its owner l06_cth with this change; and the selenium
itself, entering as dietary selenite at a rate that is zero by default.
How the product is used next: H2Se joins the reduced selenium pool that
SEPHS2 activates with ATP (l10_sephs2), feeding selenophosphate to
SEPSECS (l06_sepsecs) and the selenocysteine machinery. The GSSG made
on the way goes to glutathione reductase (l06_gsr) at the cost of NADPH,
so reducing one selenium costs the cell three disulfides and the NADPH
to undo them.

The two steps before the asked one are included, since without them the
selenopersulfide has no source: selenite condenses with GSH to
selenodiglutathione, which GSH reduces to the selenopersulfide. All
three are non-enzymatic in this account, which is how the classical
chemistry runs, so no enzyme is debited and the NADPH-dependent
glutathione reductase route to the same intermediates is left out, not
set to zero.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_sephs2 import available
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SeleniteReduction(Component):
    source = (
        "PMID 1569062, the event's reference, as recalled and not "
        "re-read here, with the classical Painter chemistry: selenite "
        "plus four GSH gives selenodiglutathione, GSSG and water; GSH "
        "then reduces the selenodiglutathione to the selenopersulfide; "
        "and a third GSH releases hydrogen selenide with another GSSG. "
        "Six GSH and three GSSG per selenium in all. No rate constant "
        "is taken from it. Assumed: 1/(U T) for each step at unit "
        "selenium species and unit GSH, the dilute coefficient this "
        "cell uses for non-enzymatic thiol chemistry, with water and "
        "protons buffered and no reverse reaction. One selenium "
        "equivalent passes through each species, so the three new "
        "stocks plus the reduced pool conserve it. The rates are the "
        "replaceable part; nothing here is calibrated."
    )
    selenite: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    persulfide: Stock = reads_amount(U)
    selenide: Stock = reads_amount(U)
    intake = parameter(0 * U / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=external("dietary_selenite"), target=selenite, rate=intake,
                 publish_total=True)
    condense = cycle(rate=activity * selenite * thiol,
                     per_cycle=[spend(1, selenite), spend(4, thiol), form(1, conjugate),
                                form(1, disulfide)],
                     publish_extent=True)
    reduce_once = cycle(rate=activity * conjugate * thiol,
                        per_cycle=[spend(1, conjugate), spend(1, thiol), form(1, persulfide),
                                   form(1, disulfide)],
                        publish_extent=True)
    release = cycle(rate=activity * persulfide * thiol,
                    per_cycle=[spend(1, persulfide), spend(1, thiol), form(1, selenide),
                               form(1, disulfide)],
                    publish_extent=True)


# Owned here: selenite and the two selenium-glutathione intermediates.
# Cytosolic GSH keeps its owner (l06_cth), where its policy is added with
# this change; GSSG keeps l06_gsr and the reduced selenium pool keeps
# l10_sephs2 with its own accounting.
selenite = cell.stock(cytosol, "cytosolic_selenite", U)
conjugate = cell.stock(cytosol, "selenodiglutathione", U)
persulfide = cell.stock(cytosol, "glutathione_selenopersulfide", U)
parts: tuple[Component, ...] = (
    SeleniteReduction(selenite=selenite, thiol=gsh, disulfide=gssg, conjugate=conjugate,
                      persulfide=persulfide, selenide=available).named("l06_selenite_gsh_reduction"),
    Access(pool=conjugate).named("l06_selenodiglutathione_access"),
    Access(pool=persulfide).named("l06_selenopersulfide_access"),
)
# Switch the intake on to drive the selenoprotein arm from selenite.
start: dict[Stock, Quantity] = {selenite: 0 * U, conjugate: 0 * U, persulfide: 0 * U}
