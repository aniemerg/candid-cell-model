"""ER gp78 docks a VCP hexamer and couples INSIG1 tagging to its extraction.

Complex Portal CPX-8134 (ECO:0000353): VCP P55072(6) with AMFR
(gp78) Q9UKV5, copy number unresolved. PMID 16275660 (human
proteome arrays and pull-downs): AMFR is a direct VCP partner. PMID
17872946, already used by l09_svip (cultured cells): SVIP competes
with gp78 for VCP at the ER. PMID 36825201 and PMID 28819009 review
the VCP-interacting motif that such partners place on the VCP N
domain. No rate is reported.

The cell had gp78 tagging INSIG1 and reaching VCP only through
UBAC2:FAF2 and the UFD1:NPL4 motor (l09_faf2). SVIP held hexamers
with nothing to compete against. Add the direct pair. One free ER
gp78 docks one unloaded hexamer, reversibly. gp78 in the pair still
tags INSIG1 at the l09_faf2 rate, and the pair extracts tagged
INSIG1 to the cytosol with one ATP. Docked gp78 is not offered to
the TMUB1 bridge, and the docked hexamer does not load UFD1:NPL4.
Both are simplifications of a six-site ring.

Which limits: by default gp78, an optional input that is zero. With
gp78 supplied, the unloaded hexamer limits. SVIP, UFD1:NPL4 loading,
UBXD1, YOD1 and the HSF1 sensor draw on the same hexamers, so SVIP
now lowers gp78-coupled extraction, as PMID 17872946 reports for
ERAD. The shared substrate is INSIG1. Follow extracted INSIG1 to
its proteasome and peptide stocks in l09_faf2. Free INSIG1 falls, so
SCAP retention and reductase capture see fewer sites. Silent without
gp78.

Compare extracted INSIG1 and free INSIG1 at equal gp78 across SVIP
and hexamer supply. Count one gp78 and one hexamer in the pair.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_faf2 import gp78, released, tagged
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_vcp import hexamer
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_insig1 import insig1
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class VimDocking(InhibitorBinding):
    source = (
        "CPX-8134, PMID 16275660. Assumed, the SVIP values of "
        "l09_svip so the two competitors are matched: 1/(U T) "
        "capture and 2 T mean residence. One gp78 per hexamer. "
        "No ATP for docking."
    )


class CoupledTagging(Tagging):
    source = (
        "PMID 17043353 as in l09_faf2. Assumed unchanged ligase "
        "activity of docked gp78: 1/(U U T), one donor package per "
        "INSIG1."
    )


class RecruitedExtraction(Component):
    source = (
        "Borrow the l09_faf2 and l09_vcp extraction value, "
        "1/(U U T) at unit pair and ATP, one representative ATP per "
        "client with water buffered. The pair is retained."
    )
    pair: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    extract = cycle(rate=activity * pair * tagged * atp,
                    per_cycle=[move(1, tagged, released), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


pair = cell.stock(cytosol, "er_gp78_vcp", U)
parts: tuple[Component, ...] = (
    VimDocking(inhibitor=gp78, partner=hexamer, bound=pair).named("l09_gp78_vcp_docking"),
    CoupledTagging(ligase=pair, donor=donor, client=insig1, tagged=tagged).named("l09_gp78_vcp_tag_insig1"),
    RecruitedExtraction(pair=pair, tagged=tagged, released=released, atp=atp_c, adp=adp_c,
                        pi=phosphate_c).named("l09_gp78_vcp_extract_insig1"),
)
# Free gp78 keeps the policy in l09_tmub1, the hexamer the one in l09_hsf1,
# tagged INSIG1 the one in l09_faf2 and free INSIG1 the one in l11_insig1.
start: dict[Stock, Quantity] = {pair: 0 * U}
