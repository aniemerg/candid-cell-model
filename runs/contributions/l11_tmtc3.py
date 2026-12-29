"""Allow a second CDH1 G-strand O-mannose before tail phosphorylation.

Compare Dol-P-Man use by PIGB as TMTC3 supply varies. Count single
and double glycoforms as one CDH1 each. Add both glycosylation extents
to track mannose residues after glycoforms merge at the CK2 product.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dolichol import dol_p
from runs.contributions import l06_cdh1_ck2 as tail
from runs.contributions.l06_tmtc3 import active, marked, CadherinMannose, TailAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_pigb import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdditionalGStrand(CadherinMannose):
    source = (
        "Q6ZXV5 RHEA:17377. O-Mannose Glycosylations Influence "
        "E-Cadherin Functional Interactions, PII S1535947626000551, "
        "CDH1 EC2-4 G-strand sites assigned to TMTC3. Track a second "
        "site on a distinct repeat. Assume sequential accessibility "
        "during the pre-CK2 window and the same 1/(U² T) transfer "
        "scale as the first site. No inferred adhesion effect."
    )


double = cell.stock(cytosol, "er_procdh1_two_oman_0p", U)
parts: tuple[Component, ...] = (
    TailAccess(substrate=marked).named("single_oman_cdh1_access"),
    AdditionalGStrand(active=active, donor=donor, carrier=dol_p, target_site=marked, product=double),
    tail.CadherinTailTransfer(kinase=tail.active, before=double, after=tail.mono,
                              atp=atp_c, adp=adp_c).named("cdh1_two_oman_tail_transfer"),
)
start: dict[Stock, Quantity] = {double: 0 * U}
