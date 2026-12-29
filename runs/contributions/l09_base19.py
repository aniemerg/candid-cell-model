"""R-HSA-9907954. PMID 19490896 mammalian base assembly.
Join the S5b module first with the p28 module then the p27
module and Rpn2. Kits carry one each of the listed constituents.
Assembly chaperones remain implicit in completed base equivalents
until regulatory particle maturation. No ATPase cycle inferred
from pairing. Replace the initial 0.5 U intact bases one for one.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_lp3 import LidAssociation
from runs.contributions.l09_psmg3 import base
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BaseAssociation(LidAssociation):
    source = (
        "Borrow 1/(U T) lid association for each productive base "
        "encounter. Assume Rpn2 arrives after the last ATPase pair "
        "and omit partial disassembly over this short pulse."
    )


rpt1, rpt2, partners, p28, p27, rpn2, pair, s5b, partial, hexamer = (
    cell.stock(cytosol, name, U) for name in (
        "free_psmc2", "free_psmc1", "psmd5_psmd2_kit", "p28_rpt3_rpt6_rpn14",
        "p27_rpt5_rpt4", "free_psmd1", "psmc2_psmc1", "s5b_rpt1_rpt2_rpn1",
        "s5b_p28_base_intermediate", "six_atpase_base_before_rpn2",
    )
)
# R-HSA-9907948, PMIDs 19490896 and 28689658. HEK293T and
# recombinant human proteins support pairing. Assume the dimer
# precedes PSMD9 (p27) capture in this assembly pulse.
rpt5, rpt4, psmd9, pair54 = (
    cell.stock(cytosol, name, U)
    for name in ("free_psmc3", "free_psmc6", "free_psmd9", "psmc3_psmc6")
)
# R-HSA-9907951 and R-HSA-9907979. One Rpt3:Rpt6 pair
# recruits p28 and Rpn14. Assume PAAF1 first for this branch,
# without requiring an exclusive order of chaperone association.
rpt3, rpt6, psmd10, paaf1, pair36, supported = (
    cell.stock(cytosol, name, U) for name in (
        "free_psmc4", "free_psmc5", "free_psmd10", "free_paaf1",
        "psmc4_psmc5", "psmc4_psmc5_paaf1",
    )
)
parts: tuple[Component, ...] = tuple(
    BaseAssociation(scaffold=a, partner=b, product=c).named(name)
    for a, b, c, name in (
        (rpt3, rpt6, pair36, "pair_rpt3_rpt6"),
        (pair36, paaf1, supported, "engage_paaf1"),
        (supported, psmd10, p28, "form_p28_module"),
        (rpt5, rpt4, pair54, "pair_rpt5_rpt4"),
        (pair54, psmd9, p27, "form_p27_module"),
        (rpt1, rpt2, pair, "pair_rpt1_rpt2"),
        (pair, partners, s5b, "form_s5b_module"),
        (s5b, p28, partial, "join_s5b_p28"),
        (partial, p27, hexamer, "add_p27_module"),
        (hexamer, rpn2, base, "add_rpn2"),
    )
)
start: dict[Stock, Quantity] = {
    **{s: 0.5 * U for s in (rpt1, rpt2, partners, rpt3, rpt6, psmd10, paaf1,
                                 rpt5, rpt4, psmd9, rpn2)},
    **{s: 0 * U for s in (pair36, supported, p28, pair54, p27, pair, s5b, partial, hexamer)},
}
