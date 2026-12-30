"""One BRPF1 scaffold can commit shared MEAF6 to either KAT7 or KAT6A.

P55201, PMIDs 24065767 and 16387653 support scaffold-specific H3
targeting in HBO1 assemblies. Select ING5. Model one of each partner
per assembled unit. Assume BRPF1 captures ING5 then MEAF6 before
stable commitment to an available catalytic subunit. This is a
bookkeeping order. Compare with the BRPF1-containing KAT6A choice
(PMID 32010779) on the existing K23 cohort. Use additional free
subunits only, outside preassembled inputs and optional intact supply.

At fixed MEAF6 and matched KAT inputs vary BRPF1. Track MEAF6 left
for TIP60, K14 acetylation against BRPF3 and K23 competition with
UHRF1. Count one scaffold and ING5 from pairing onward, one MEAF6
from trimer onward and one KAT in each mature product until intact
loss. One shared donor per K14 write returns one CoA. No new H3.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions import l05_brpf3 as h, l07_kat6a
from runs.contributions.l02_meaf6 import TipAssembly, meaf6
from runs.contributions.l07_k18 import K18Writing
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class BrpfCapture(TipAssembly):
    source = "Assume stable assembly at 1/(U T) per encounter, matching TIP60."


class BrpfTransfer(K18Writing):
    source = "PMID 24065767. Match BRPF3-HBO1 0.125/(U² T) K14 transfer for equal-input comparison."


brpf1, ing5, kat7, kat6a, pair, trimer, active = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_brpf1", "free_ing5", "free_kat7", "free_kat6a", "brpf1_ing5", "brpf1_ing5_meaf6", "brpf1_hbo1",
))
start: dict[Stock, Quantity] = {x: 0 * U for x in states}
parts: tuple[Component, ...] = (
    *(BrpfCapture(subunit=x, partners=y, channel=z).named(f"brpf1_join_{i}")
      for i, (x, y, z) in enumerate(((brpf1, ing5, pair), (meaf6, pair, trimer),
                                    (kat7, trimer, active), (kat6a, trimer, l07_kat6a.active)))),
    *(RemodelerAccess(pool=x).named(f"brpf1_access_{i}")
      for i, x in enumerate((brpf1, ing5, meaf6, trimer, kat6a, kat7))),
    *(rule for x in (brpf1, ing5, kat6a, kat7) for rule in (
        pt.synthesis(x, 0 * U / T, source="Optional imported subunit supply."),
        pt.degradation(x, 0.05 / T, source="Borrow KAT6A 20 T lifetime while free."),
    )),
    pt.degradation(active, 0.1 / T, source="Match BRPF3-HBO1 intact loss over 10 T."),
    BrpfTransfer(enzyme=active, acceptor=h.h3, marked=h.h3ac, donor=h.acetyl_coa,
                 coa=h.coa, activity=0.125 / (U * U * T)),
)


# KAT7 (UniProt O95251, RHEA:21992) supplies the nucleus pool read by BrpfCapture.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "KAT7", kat7, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# ING5 (UniProt Q8WYH8) supplies the nucleus pool read by BrpfCapture.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_ing5 = expression_sources.replace_supply(
    parts, "ING5", ing5, route="nuclear", existing_message=True,
)
parts = expression_birth_ing5.parts
start.update(expression_birth_ing5.start)
