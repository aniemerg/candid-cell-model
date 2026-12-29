"""P52565. A finite RhoGDI-alpha pool holds soluble prenylated RhoA.

The limiting subunit this question asks for is the inhibitor itself.
UniProtKB P52565 gives the function as controlling Rho protein
homeostasis, and the GO term for regulation of Rho protein signal
transduction rests on PMID 8262133 (Leffers et al., Exp Cell Res
1993;209:165-174): two human Rho GDI proteins were identified, and
overexpressing them in differentiated keratinocytes rounded the cells
and removed stress fibres, focal contacts and adhesion belts, which the
authors read as mimicking Rho inactivation. That is qualitative and in
human cells: raising GDI withdraws Rho activity. The record names no
particular Rho GTPase and does not separate membrane extraction from
inhibition of nucleotide exchange, so neither is asserted here.

Why this pool and this client. l05_ggtase prenylates RhoA with GGTase-I
and GGPP, then moves it between a soluble prenylated state and the
membrane, and its own note says that buffered GDI availability, release
and further processing were folded into those effective rates. So the
GDI was already present in this cell as a constant inside a rate rather
than as a stock that can run out. This module makes it a stock: a finite
RhoGDI-alpha cohort binds soluble prenylated RhoA one to one and lets it
go again. RhoA is the one prenylated Rho this cell carries, which is why
it is the client; the RAC1-GDP held by RhoGDI-beta in l12_arhgdib is a
different GTPase with a different inhibitor and is untouched.

What changes. While held, a RhoA is out of soluble_prenylated_rhoa, the
pool l05_ggtase moves to the membrane, so membrane RhoA falls as GDI
rises, which is the direction the record reports for stress fibres and
focal contacts; the membrane RhoA readers, among them l02_arhgap18 and
l01_ednra, see that fall. Running the GDI pool down has the opposite
effect, which is what making it finite buys. Neither partner is
consumed: the complex returns both.

Values. Measured in the source: that human Rho GDIs exist as distinct
proteins and that raising them mimics Rho inactivation in human
keratinocytes. Not in it: any affinity, rate, stoichiometry, the Rho
family member, or the mechanism. Borrowed: 1/(U T) association and a
2 T residence, the values l12_arhgdib uses for RhoGDI-beta holding
RAC1-GDP, so the two inhibitors work on one scale. Assumed: one RhoA per
GDI, that a held RhoA cannot associate with the membrane, that the
prenylated soluble form is the client rather than the membrane form,
which keeps this arm out of the effective extraction flow l05_ggtase
already owns, and an effective GDI supply off by default with a 20 T
free lifetime, since no Translation in this cell makes ARHGDIA and its
amount is unknown, not zero.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ggtase import soluble
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaSequestration(Component):
    """One RhoGDI-alpha holding one soluble prenylated RhoA."""
    source = (
        "PMID 8262133, direction only: raising human Rho GDI mimics Rho "
        "inactivation in keratinocytes. No rate, affinity or family "
        "member is given. Borrow the 1/(U T) encounter and 2 T "
        "residence l12_arhgdib uses for RhoGDI-beta with RAC1-GDP. One "
        "RhoA per inhibitor, both partners retained in the complex and "
        "returned on release, and a held RhoA cannot reach the membrane."
    )
    gdi: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    extract = cycle(rate=binding * gdi * rho,
                    per_cycle=[move(1, rho, held), spend(1, gdi)], publish_extent=True)
    give_back = cycle(rate=off * held,
                      per_cycle=[move(1, held, rho), form(1, gdi)])


gdi = cell.stock(cytosol, "available_rhogdi_alpha", U)
held = cell.stock(cytosol, "rhogdi_alpha_prenyl_rhoa", U)
parts: tuple[Component, ...] = (
    AlphaSequestration(gdi=gdi, rho=soluble, held=held).named("l12_arhgdia_rhoa_capture"),
    Access(pool=gdi).named("l12_rhogdi_alpha_access"),
    Access(pool=held).named("l12_rhogdi_alpha_rhoa_access"),
    synthesis(gdi, 0 * U / T, source=(
        "Optional RhoGDI-alpha cohort, off by default. No Translation in this "
        "cell makes ARHGDIA and the cytosolic amount is unknown, not zero. "
        "Making it finite is the point: l05_ggtase had it as a constant."
    )),
    degradation(gdi, 0.05 / T, source=(
        "Assume a 20 T free lifetime, the convention for the other unsupplied "
        "cohorts here. RhoA-bound inhibitor is protected."
    )),
)
# soluble_prenylated_rhoa is spent by membrane association in l05_ggtase
# and by this capture, so its owner now carries the one allocation policy
# for it. The complex counts once toward RhoA and once toward ARHGDIA.
# Compare membrane RhoA, soluble prenylated RhoA and ARHGAP18 substrate
# across the RhoGDI-alpha cohort at fixed GGTase-I and GGPP.
start: dict[Stock, Quantity] = {gdi: 0 * U, held: 0 * U}
