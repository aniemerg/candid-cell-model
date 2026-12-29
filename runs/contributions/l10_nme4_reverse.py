"""R-HSA-482812. NME4 charges from a (d)NTP, so ADP can leave as ATP.

The reverse of R-HSA-482804. l03_nme4 already charges the enzyme from
ITP and gives the phosphate back to ADP through its `restore` cycle, so
the inosine half of this event is present; the thymidine half is not,
because that module kept dTTP as a forward sink, and the guanine half is
not, because l10_nme4_gdp only sent GDP forward. This adds the two
missing charging steps on the same resting sites and the same
phosphohistidine pool:

    GTP  + enzyme -> GDP  + enzyme-P      then enzyme-P + ADP -> ATP
    dTTP + enzyme -> dTDP + enzyme-P      (the `restore` cycle there)

so both pairs of arms become reversible, as a nucleoside diphosphate
kinase should be, and neither this cell's GTP nor its dTTP is a one-way
sink any more.

What limits the step is ADP. The phosphate only leaves the enzyme toward
ATP while ADP is available, so a cell drawing down its adenylate charge
pulls phosphate out of the guanine and thymidine triphosphates and into
ATP. What another component sees: more ATP for the reactions that spend
it, fewer GTP for the GTPases and elongation factors that take it from
the l10_cyclase pool, and less dTTP, which relieves the dTTP inhibition
DCTD (l01_dctd) and the ADP-selective reductase (l05_rnr_gdp) carry. As
with the other arms, the NME4 cohort starts empty in l03_nme4, so with no
NME4 pulse none of this runs.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dtdp, dttp
from runs.contributions.l03_nme4 import active, charged
from runs.contributions.l10_cyclase import gdp, gtp


class TriphosphateCharging(Component):
    source = (
        "Measured: Reactome R-HSA-482812 gives the reaction as (d)NTP plus "
        "ADP to (d)NDP plus ATP with NME4 (O00746) as catalyst group, the "
        "mirror of R-HSA-482804, so GTP and dTTP are inside the event's own "
        "(d)NTP set. Milon et al. 2000 J Biol Chem 275:14264 (PMID "
        "10799505) established nm23-H4 as a mitochondrial nucleoside "
        "diphosphate kinase; the ping-pong phosphohistidine mechanism these "
        "two events share is what makes the enzyme reversible, which is the "
        "reason the arms are written as separate charging and discharging "
        "steps here rather than as one overall conversion. "
        "Borrowed: the resting-site and phosphohistidine stocks with their "
        "policies and the optional NME4 supply and loss, all owned by "
        "l03_nme4, and the 2/(U T) coefficient it applies to every arm. The "
        "discharge to ADP is its `restore` cycle and is not repeated here, "
        "so one phosphate and one ADP are counted once per round trip. "
        "Assumed: the same coefficient for the two new charging steps. "
        "Schaertl et al. 1998 J Biol Chem 273:5662 (PMID 9488696), "
        "transient kinetic analysis of human nucleoside diphosphate kinase, "
        "is the event's reference for relative specificity among the "
        "nucleotides and for the two-step kinetics; this cell transfers no "
        "constant from it, so equal coefficients are the neutral reading "
        "and the charging and discharging steps carry no measured "
        "asymmetry. A measured phosphoryl transfer potential for each "
        "nucleotide would replace them, and would set the real direction of "
        "each arm. Until then treat the direction of net flow in any run as "
        "a consequence of the starting amounts, not as a prediction."
    )
    resting: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    dttp: Stock = reads_amount(U)
    dtdp: Stock = reads_amount(U)
    rate_constant = parameter(2 / (U * T), nonnegative=True)
    from_gtp = cycle(
        rate=rate_constant * resting * gtp,
        per_cycle=[move(1, resting, charged), move(1, gtp, gdp)], publish_extent=True,
    )
    from_dttp = cycle(
        rate=rate_constant * resting * dttp,
        per_cycle=[move(1, resting, charged), move(1, dttp, dtdp)], publish_extent=True,
    )


# No new stock and no new turnover. Every pool here already carries one
# allocation policy: the resting sites and the phosphohistidine in l03_nme4,
# the GTP in l10_cyclase, and the dTTP in l10_pkm.
parts: tuple[Component, ...] = (
    TriphosphateCharging(resting=active, charged=charged, gtp=gtp, gdp=gdp,
                         dttp=dttp, dtdp=dtdp).named("l10_nme4_ntp_charging"),
)
start: dict[Stock, Quantity] = {}
