"""A SMAD3:SMAD4, p107 and E2F4:DP1 complex holds the MYC slot silent.

R-HSA-2127257, with R-HSA-9736984 and R-HSA-1484099 for its use.
PMID 12150994 (epithelial context) found Smad3 with E2F4/5, DP1
and the corepressor p107 preassembled in the cytoplasm. With
TGF-beta the complex enters the nucleus, joins Smad4, binds a
composite Smad-E2F site on c-myc and represses it. No rate or
stoichiometry is given.

p107 (RBL1) had no stock. Add nuclear RBL1 with one effective
supply and one first-order loss, balanced at 1 U. That supply
absorbs translation and import, and no abundance for it is in the
hepatocyte tables. Use the existing preassembled E2F4:DP1 pulse and
the 2:1 SMAD3:SMAD4 trimer. E2F5 and DP2 have no free stock and are
unknown, not zero. Assemble in the nucleus in two reversible steps,
p107 with E2F4:DP1 and then the trimer, which stands in for
cytoplasmic preassembly and joint entry. Assume one of each per
complex, 1/(U T) contacts and 2 T residence. The complex takes the
shared MYC transcription slot and gives no output there.

The trimer is the incoming limit: it appears only after TGFBR1
activity, while E2F4:DP1 is an optional pulse. Compare a TGFBR1
pulse with and without E2F4:DP1. Each held slot is lost to ESR1 with
NCOA5, the TCF7L2 loop and the NOTCH1 ternary, so MYC message, HuR
occupancy and MYC translation fall. Trimer is drawn from SERPINE1,
FOXO3, menin and Sp1 routes, and E2F4:DP1 from Multicilin and GMNC.
Count every member once per complex, on or off the slot.
Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l12_ncoa5 as myc
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_smad7_pai import trimer
from runs.contributions.l12_mcidas import pair as e2f4_dp1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RepressorContact(SkaPairing):
    source = "PMID 12150994 for membership only. Assume 1/(U T) encounter and 2 T residence at each step."


class SilentMycSite(PromoterBinding):
    source = (
        "PMID 12150994 composite Smad-E2F site. Borrow open chromatin gating, 1 T "
        "association and 2 T residence. The held slot has no output."
    )


rbl1, module, repressor, held = states = tuple(cell.stock(nucleus, key, U) for key in (
    "available_rbl1", "rbl1_e2f4_dp1", "smad3_smad4_rbl1_e2f4_dp1",
    "myc_site_smad3_smad4_rbl1_e2f4_dp1",
))
parts: tuple[Component, ...] = (
    synthesis(rbl1, 0.05 * U / T, source="Assume balanced nuclear delivery at unit abundance."),
    degradation(rbl1, 0.05 / T, source="Assume 20 T free nuclear lifetime. No hours/T map."),
    RemodelerAccess(pool=rbl1).named("l07_rbl1_access"),
    RepressorContact(first=e2f4_dp1, second=rbl1, pair=module).named("l07_rbl1_e2f4_dp1_contact"),
    RemodelerAccess(pool=module).named("l07_rbl1_e2f4_dp1_access"),
    RepressorContact(first=trimer, second=module, pair=repressor).named("l07_smad3_rbl1_e2f4_contact"),
    RemodelerAccess(pool=repressor).named("l07_smad3_rbl1_e2f4_access"),
    SilentMycSite(free=repressor, vacant=myc.vacant, bound=held, opened=ac.opened,
                  closed=ac.closed).named("l07_myc_smad3_rbl1_e2f4_hold"),
)
start: dict[Stock, Quantity] = {**{s: 0 * U for s in states}, rbl1: 1 * U}
