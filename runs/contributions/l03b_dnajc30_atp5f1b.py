"""DNAJC30 (Q96LL9) renewal of the catalytic beta subunit in assembled ATP synthase.

UPB-P00846-Q96LL9 reports MT-ATP6 (P00846) with DNAJC30 as a partner, both at
the mitochondrial inner membrane. The interaction alone is not a mechanism, so
this file takes the consequence the primary record supports. Tebbenkamp et al.
2018, Cell 175:1088-1104, PMID 30318146, show DNAJC30 (WBSCR18) in a complex
with ATP synthase subunits and report that the exchange, i.e. renewal, of
F1 subunits in already assembled complex V slows without DNAJC30, with lower
complex V activity in Dnajc30-null mouse neurons. The partner record is
therefore read here as: DNAJC30 is the co-chaperone of an in-place beta
(ATP5F1B) swap, not a step of de novo assembly. Stenton et al. 2021,
J Clin Invest 131:e138267, and the later DNAJC30 LHON series (PMID 37244256)
independently place DNAJC30 as an inner-membrane subunit-exchange factor whose
loss lowers OXPHOS capacity. Measured: the partner identity, the compartment,
and the direction of the effect on complex V. Assumed: every rate constant
below, the one-beta-per-event stoichiometry and the single ATP per swap.

What changes over time: an assembled, catalytically competent monomer wears
into a form whose beta site must be replaced, and DNAJC30 returns it to the
active pool while consuming a free mature ATP5F1B. What another component
sees: runs.contributions.l10_respiration reads active_atp_synthase for both
rotation (so matrix ATP output moves) and crista dimer formation, and
runs.contributions.l03_atp5f1b's free beta pool is drawn down in competition
with head assembly and with the LONP1 and CLPXP routes on the same pool.
Material use is accounted on both sides: the incoming beta is spent, the
displaced one leaves as a retired equivalent, and the complex is retained.

Implemented and not executed in this run. No simulation supports the numbers.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_atp5f1b import beta
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import active_v, phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaWear(Component):
    """Loss of a usable catalytic site from an assembled monomer.

    No measurement of a per-complex beta damage rate in human mitochondria was
    found, so this is an assumed first-order step. 0.02/T at the 10 min/T clock
    of l03_slc25a13 gives a ~35 T (about 6 h) mean time to one exchange-ready
    site per complex, chosen to be slow against rotation yet visible within a
    run. It absorbs oxidative damage, nucleotide-site inactivation and any
    other cause of renewal into one route. Dimers and paired dimers in
    l10_respiration are left alone: only free monomers wear here, which
    understates total wear.
    """

    active: Stock = reads_amount(U)
    worn: Stock = reads_amount(U)
    wear = parameter(0.02 / T, nonnegative=True)
    lose_site = cycle(
        rate=wear * active,
        per_cycle=[spend(1, active), form(1, worn)],
        publish_extent=True,
    )


class Dnajc30Exchange(Component):
    """DNAJC30-dependent in-place replacement of the worn beta subunit.

    Rate is first order in the co-chaperone, in the worn complex and in free
    mature ATP5F1B, so the swap stops when any one is absent and no rate
    divides by a pool that can empty. The constant is assumed: 0.5/(U*U*T)
    gives roughly 1 T per event at unit pools, the same encounter timescale
    used for ATP5F1B capture in l03_atp5f1b. DNAJC30 carries a J domain, so
    one ATP hydrolysis by the matrix HSPA9 machinery is charged per swap,
    borrowed from the generic J-protein cycle, not measured for DNAJC30;
    HSPA9 itself is lumped into this constant rather than held as a partner.
    The displaced subunit is booked as a retired equivalent for the proteases
    in l03_lon_beta and l03_clpxp_beta to account for, and is not returned to
    the free pool. The complex is retained, as the catalyst of its own repair
    is DNAJC30, which is released unchanged.
    """

    cochaperone: Stock = reads_amount(U)
    worn: Stock = reads_amount(U)
    fresh: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    exchange = parameter(0.5 / (U * U * T), nonnegative=True)
    swap = cycle(
        rate=exchange * cochaperone * worn * fresh,
        per_cycle=[
            spend(1, worn), spend(1, fresh), spend(1, atp),
            form(1, active), form(1, retired), form(1, adp), form(1, pi),
        ],
        publish_extent=True,
    )


cochaperone = cell.stock(matrix, "free_dnajc30", U)
worn = cell.stock(matrix, "atp_synthase_worn_beta_site", U)
retired = cell.stock(matrix, "exchanged_atp5f1b_equivalents", U)

# No DNAJC30 translation is modeled anywhere in this cell, so supply and loss
# come from runs.protein_turnover as in runs.methylation, one owner each, and
# they absorb transcription, cytosolic translation and TOM/TIM import. The
# coefficient is borrowed from the free MAIP1 lifetime used in l03_maip1, a
# small inner-membrane partner protein; no DNAJC30 half-life measurement was
# located. Supply balances 1 U of free co-chaperone at steady state.
dnajc30_loss = 0.05 / T
parts: tuple[Component, ...] = (
    BetaWear(active=active_v, worn=worn).named("l03b_atp_synthase_beta_wear"),
    Dnajc30Exchange(
        cochaperone=cochaperone, worn=worn, fresh=beta, active=active_v,
        retired=retired, atp=atp_m, adp=adp_m, pi=phosphate,
    ).named("l03b_dnajc30_beta_exchange"),
    synthesis(cochaperone, dnajc30_loss * (1 * U), source="Balance 1 U free DNAJC30."),
    degradation(cochaperone, dnajc30_loss, source="Borrow the free MAIP1 lifetime of l03_maip1."),
)
# To illustrate the reported loss of function, set the exchange constant to
# zero: worn complexes then accumulate, active_atp_synthase falls, and both
# rotation and crista dimer formation in l10_respiration decline while free
# ATP5F1B is spared. Not run here.
start: dict[Stock, Quantity] = {
    cochaperone: 1 * U, worn: 0 * U, retired: 0 * U,
}
