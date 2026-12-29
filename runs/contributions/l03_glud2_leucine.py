"""GP-P49448-0004353. Leucine opens GLUD2 far wider, and then GTP can close it.

PMID 11032875 (Plaitakis 2000, abstract read; human GLUD1 and GLUD2
expressed in Sf9 cells and purified): 1 mM L-leucine raised the
GLUD2-derived enzyme by about 1600% against about 75% for GLUD1.
About 0.1 mM, near tissue levels, did little to either alone, but
10-50 micromolar ADP sensitized both to leucine. Non-activated GLUD1
was strongly inhibited by GTP (IC50 0.20 micromolar) while
non-activated GLUD2 was insensitive (IC50 above 5 mM); GLUD2 activated
by ADP or leucine did become sensitive, at higher GTP than GLUD1.

l03_glud2 runs the GLUD2 sites at an ADP-responsive 5% of the GLUD1
maximum and left leucine implicit, as l03_glud1_leucine records for
GLUD1. Here matrix leucine of l03_lars2, with matrix ADP, moves GLUD2
sites into an activated cohort that carries both NAD-linked directions
near the GLUD1 maximum. Matrix GTP of l12_mocs1 then closes that
cohort only, weakly, leaving the resting sites ungated.

Another component sees glutamate oxidation by the neural cohort, and
with it 2-oxoglutarate, NADH and ammonium for the cycle, complex I and
CPS1, swing with matrix leucine. BCAT2 and leucyl-tRNA charging spend
that leucine and end the signal, and BCAT2 remakes glutamate from it.
Reductive amination responds in the same proportion, so a leucine rise
with abundant ammonium and NADH can instead hold glutamate.

GLUD2 sites start empty in l03_glud2, an optional neural cohort, so
the default cell is unchanged. Sites are conserved across resting,
activated and GTP-closed forms, each retiring at the rate l03_glud2
borrows. Leucine, ADP and GTP are read and not consumed, as in
l10_glud1_gtp. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l10_glud1 as g
from runs.contributions.l03_glud2 import active, amination
from runs.contributions.l03_lars2 import amino as leucine
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class LeucineActivation(Component):
    source = (
        "PMID 11032875 for the direction, the 1600% magnitude and the "
        "ADP sensitization. Assumed, since U is not mapped to mM: 1/T "
        "activation at saturating leucine and ADP with 1 U midpoints "
        "for both and a tenth of the effect without ADP, matching "
        "l03_glud1_leucine so the two isoenzymes differ only in what "
        "the activated form does. Relaxation 0.5/T, the reopening "
        "scale of l10_glud1_gtp, so about two thirds of the sites are "
        "activated at 1 U leucine and 1 U ADP."
    )
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    leucine: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    opening = parameter(1 / T, nonnegative=True)
    relaxation = parameter(0.5 / T, nonnegative=True)
    alone = parameter(0.1, within=(0, 1))
    half_leucine = parameter(1 * U, within=(0.001, 1000))
    half_adp = parameter(1 * U, within=(0.001, 1000))
    activate = flow(
        source=resting, target=activated,
        rate=opening * resting * leucine / (half_leucine + leucine)
             * (alone + adp / (half_adp + adp)),
        publish_total=True,
    )
    relax = flow(source=activated, target=resting, rate=relaxation * activated)


class ActivatedGlud2(amination(0.425 / (U * U * T), 0.18, include_oxidation=True)):
    source = (
        "Measured ratio, PMID 11032875 with PMID 22658952. The resting "
        "GLUD2 cohort of l03_glud2 sits at 5% of the GLUD1 maximum of "
        "0.5/(U U T); a 1600% rise takes it to about 85% of that "
        "maximum, so 0.425/(U U T) here. The remaining ADP gain of "
        "0.18 brings the activated cohort to the GLUD1 maximum at "
        "saturating ADP and no further, since no study here reports "
        "GLUD2 exceeding it. Both NAD-linked directions share the "
        "coefficient, as in l03_glud2. GTP acts through the gate below, "
        "not through this law."
    )


class ActivatedPurineGate(Component):
    source = (
        "PMID 11032875: activated GLUD2 is inhibited by GTP, at "
        "substantially higher concentrations than GLUD1, and the "
        "resting form is not. Assumed a tenth of the 0.5/(U T) closing "
        "of l10_glud1_gtp, with its 0.25/T ADP-doubled reopening, so "
        "about a sixth of the activated cohort is closed at 1 U GTP "
        "and 1 U ADP against half of GLUD1. No closing of resting "
        "GLUD2. A closed site cannot be activated further."
    )
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    closing = parameter(0.05 / (U * T), nonnegative=True)
    opening = parameter(0.25 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    close = flow(source=opened, target=closed, rate=closing * opened * inhibitor)
    reopen = flow(source=closed, target=opened,
                  rate=opening * closed * (1 + activator / half))


activated = cell.stock(matrix, "leucine_activated_glud2_sites", U)
closed = cell.stock(matrix, "gtp_closed_activated_glud2", U)
inputs = dict(amino=g.glutamate, keto=g.alpha_ketoglutarate, nitrogen=g.ammonium,
              oxidized=g.nad, reduced=g.nadh, adp=g.adp_m)
parts: tuple[Component, ...] = (
    LeucineActivation(resting=active, activated=activated, leucine=leucine,
                      adp=g.adp_m).named("l03b_glud2_leucine_activation"),
    ActivatedGlud2(enzyme=activated, **inputs).named("l03b_activated_glud2_turnover"),
    ActivatedPurineGate(opened=activated, closed=closed, inhibitor=gtp,
                        activator=g.adp_m).named("l03b_activated_glud2_gtp_gate"),
    Access(pool=activated).named("l03b_activated_glud2_access"),
    Access(pool=closed).named("l03b_closed_activated_glud2_access"),
    degradation(activated, 0.05 / T, source="Retire activated GLUD2 at the resting rate of l03_glud2."),
    degradation(closed, 0.05 / T, source="Retire closed GLUD2 at the resting rate of l03_glud2."),
)
# Glutamate, 2-oxoglutarate, ammonium, NAD, ADP and GTP keep their
# owners' policies. Illustrative: supply a neural GLUD2 cohort and
# pulse matrix leucine at low and unit ADP, then compare NADH,
# ammonium and glutamate with and without the activation.
start: dict[Stock, Quantity] = {activated: 0 * U, closed: 0 * U}
