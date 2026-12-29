"""MAR06418. Supply the orphaned all-trans C12:2 route.

Human-GEM 2.2.0 MAR06418 (Fatty acid oxidation):
trans3,6dodecadienoyl-CoA[m] -> trans2,6dodecadienoyl-CoA[m],
gene rule ECI1, UniProt P42126, record PMID 15351645 (structure
of human ECI1; cited from the GEM record, not re-read here).
l03_trans_c12 already consumes trans-2,6 C12 through ECHS1/HADH,
ACAA2, MCAD and DECR1, but nothing produced that ester: its pool
could only sit at its starting zero. This adds the ECI1 step that
feeds it, plus the beta-oxidation turn named by Human-GEM as the
route that supplies the trans-3,6 C12 substrate.

Route choice: the all-trans C12:2 series continues the oxidation
of linoelaidoyl-CoA (9E,12E C18:2, the dietary trans isomer of
linoleate). Three turns move the distal bonds 9,12 -> 7,10 ->
5,8 -> 3,6, mirroring the cis series in l03_linoleate, whose C14
intermediate is cis-5,8 C14. The C18 and C16 trans turns and the
carnitine entry for linoelaidate are not modelled, so the C14
head here starts at zero as an unknown inflow, not as a claim
that the ester is absent. A pulse placed on it moves through to
the existing trans-3 C10 pool in l03_decr1.

Geometry: ECI1 accepts a 3E as well as a 3Z substrate, with a
preference for 3Z (P42126, the PMIDs recorded beside
l03_decr1). Both are brought to the conjugated 2E product, so
the coefficient here follows the 0.5/(U T) trans-3 value already
used for trans-3 C10 in l03_decr1.DieneReturn rather than the
1/(U T) cis-3 value in l03_oleate_c14.EnoylIsomerization. That
ratio is an assumed sensitivity choice, not a measured
equilibrium or a measured chain-length preference.

Enzyme abundance, synthesis and loss for ECI1 stay with their
owner l03_oleate_c14 (active_eci1, measured hepatocyte
half-lives 188.746 and 171.829 h, PMID 29449567 row 5788). This
module declares no enzyme stock and adds no turnover.

Implemented and not executed: no run supports these amounts.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_acads as ref
from runs.contributions import l03_trans_c12 as trans
from runs.contributions.l03_long_chain import (
    LcadEntry,
    LongHydroxyTransfer,
    LongSplit,
    lcad,
    sites,
)
from runs.contributions.l03_oleate_c14 import active as eci1
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class TransEnoylIsomerization(Component):
    """EC 5.3.3.8 on a 3E substrate, retaining the distal bond.

    Same form as l03_oleate_c14.EnoylIsomerization: one ester
    moves per event, the isomerase is read and retained, and no
    ETF, NAD+ or NADPH is drawn. The lower coefficient is the
    assumed trans-3 preference described in the module note.
    """

    source = (
        "MAR06418, gene rule ECI1 (P42126). Borrowed coefficient: "
        "0.5/(U T) from the trans-3 C10 isomerization in "
        "l03_decr1.DieneReturn, half the measured-free cis-3 value "
        "assumed in l03_oleate_c14. Assumed, not measured."
    )
    enzyme: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    rearrange = flow(source=three, target=two, rate=activity * enzyme * three,
                     publish_total=True)


# New stocks declared here, owned here, each with one start below.
c14 = cell.stock(matrix, "trans_5_8_tetradecadienoyl_coa", U)
trienoyl = cell.stock(matrix, "trans_2_5_8_c14_coa", U)
hydroxy = cell.stock(matrix, "hydroxy_3s_trans_5_8_c14_coa", U)
keto = cell.stock(matrix, "oxo_3_trans_5_8_c14_coa", U)
c12 = cell.stock(matrix, "trans_3_6_dodecadienoyl_coa", U)
# trans_2_6_c12_coa is declared, started and consumed by
# l03_trans_c12; this module only adds inflow to it.
parts: tuple[Component, ...] = (
    # Borrowed enzyme choice: l03_linoleate assigns the conditional
    # LCAD cohort to cis-5,8 C14 on the monoene evidence of
    # PMID 10832093. Use the same cohort for the 5E,8E isomer
    # without inferring a trans preference for P28330.
    LcadEntry(active=lcad, donor=c14, enoyl=trienoyl, oxidized=ref.oxidized,
              radical=ref.radical).named("lcad_trans_c14"),
    LongHydroxyTransfer(enzyme=sites, enoyl=trienoyl, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_trans_c14"),
    LongSplit(enzyme=sites, c8=keto, free=ref.coa, c6=c12,
              c2=ref.acetyl_coa).named("hadhb_trans_c14"),
    TransEnoylIsomerization(enzyme=eci1, three=c12, two=trans.enoyl).named("eci1_trans_c12"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c14, trienoyl, hydroxy, keto, c12)}
# One C14 ester carried to trans-2,6 C12 draws one free CoA and
# one NAD+ from the shared matrix pools, reduces two ETF sites and
# releases one acetyl-CoA for citrate synthesis, before
# l03_trans_c12 takes the C12 on to trans-4 C10. Raising ECI1 or
# lowering it through its own turnover now changes how fast the
# trans-3,6 C12 pool clears into that chain, where before the
# chain had no input at all.
