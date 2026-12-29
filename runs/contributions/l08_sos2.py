"""Q07890. A short-lived GRB2-SOS2 cohort shares the EGFR dock with SOS1.

Physical interaction: PMID 7629138 (human proteins, in vitro and in
cells), hSos2 binds Grb2 through its proline-rich tail with higher
apparent affinity than hSos1. No change in catalytic rate was shown
there. Demonstrated consequences: PMID 10675333 (mouse sos1-/- cell
lines), Sos2 alone forms EGFR and Shc complexes and gives normal
Ras-GTP and ERK for 10 min or less of EGF, and is less efficient
after 90 min. PMID 9372945 (NIH 3T3), half-life under 3 h for mSos2
against over 18 h for mSos1, with ubiquitin-dependent loss.

So occupying GRB2 relocates SOS2 and does not alter its chemistry
here. A pooled GRB2-SOS2 cargo takes the same ligated EGFR dimer as
the l07_egfr_mek2 SOS1 cargo, one ATP per docked dimer, and is
delivered as its own membrane GEF pool. That pool loads the shared
HRAS-GDP cohort at the SOS1 rate and retires six times faster.
HRAS-GTP then meets RASA1, the SOS1 allosteric site and RAF1 to MEK2
as before. Compare early and late HRAS-GTP and MEK2 at matched EGFR
with SOS1 cargo, SOS2 cargo or both.

GRB2 is absorbed into the supplied cargo, as for SOS1, so the
affinity difference sets cargo amount and not a rate. NRAS exchange,
the allosteric Ras site and the Galpha16-TPR1 route of PMID 20639119
are left out. Count SOS2 in cargo, docked and membrane pools.
Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_hras import gdp, gtp, off, on, phosphate_c
from runs.contributions.l09_egf import adp_c, atp_c, pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_nras import RasRenewal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SosTwoDelivery(Component):
    source = (
        "PMID 10675333 Sos2 reaches EGFR complexes after short EGF. "
        "Borrow the l07_egfr_mek2 cargo law: capture 1/(U² T) in "
        "dimer, cargo and ATP with one ATP per docked dimer, and a "
        "1 T reset that returns the dimer, leaves the factor at the "
        "membrane and releases one Pi through an implicit phosphatase."
    )
    receptor: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=k * receptor * soluble * atp,
                    per_cycle=[move(1, receptor, occupied), spend(1, soluble),
                               move(1, atp, adp)])
    release = cycle(rate=reset * occupied,
                    per_cycle=[move(1, occupied, receptor), form(1, delivered), form(1, pi)],
                    publish_extent=True)


class SosTwoExchange(RasRenewal):
    source = (
        "Q07890 RAS exchange. Borrow the SOS1 rate on HRAS, one "
        "exchange per T at unit membrane factor and donor. No "
        "measured SOS2 turnover number is transferred."
    )


soluble, docked, membrane = states = tuple(cell.stock(cytosol, name, U) for name in (
    "egfr_recruitable_grb2_sos2", "egfr_dimer_py1068_grb2_sos2", "membrane_active_sos2"))
parts: tuple[Component, ...] = (
    SosTwoDelivery(receptor=pair, soluble=soluble, occupied=docked, delivered=membrane,
                   atp=atp_c, adp=adp_c, pi=phosphate_c).named("l08b_sos2_delivery"),
    # Intrinsic hydrolysis of HRAS-GTP stays with its one owner in l06_hras.
    SosTwoExchange(enzyme=membrane, off=off, on=on, donor=gtp, displaced=gdp, pi=phosphate_c,
                   intrinsic=0 / T).named("l08b_sos2_hras_exchange"),
    # Docking and loss draw on the cargo together. The EGFR dimer and
    # both HRAS pools keep their owners' policies.
    Access(pool=soluble).named("l08b_sos2_cargo_access"),
    synthesis(soluble, 0 * U / T, source="Optional GRB2-SOS2 cargo supply."),
    *(degradation(s, 0.6 / T, source=(
        "PMID 9372945 half-lives under 3 h and over 18 h. Apply the "
        "sixfold lower bound to the SOS1 loss of 0.1/T. Hours are "
        "not mapped to T."))
      for s in (soluble, membrane)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
