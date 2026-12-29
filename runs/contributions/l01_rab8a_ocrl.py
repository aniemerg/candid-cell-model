"""P61006 with Q01968. PMID 21378754: crystal structure of GTP-Rab8A
with the OCRL Rab-binding region. Lowe syndrome substitutions at
that interface lose Rab binding and membrane targeting. PMID
22543976: OCRL supports primary cilium assembly and Rab8-dependent
protein traffic to the cilium. Prosseda 2017, J Cell Sci, PMID
28871046: loss of OCRL raises ciliary PI(4,5)P2.

Capture exchangeable OCRL on GTP-Rab8A and move it into the cilium,
where it removes the 5-phosphate from the existing ciliary
PI(4,5)P2 beside INPP5E. Less ciliary PI(4,5)P2 leaves less for
TULP3 retention in l01_inpp5e. Rab8A-GTP held by OCRL is
unavailable to PKD2 delivery, JRAB and MYO5B. OCRL drawn to the
cilium is unavailable to endosomal clearance (l11_pip4k2b) and Rab6A
Golgi capture (l11_golgi_ocrl). The route is off without Rab8A-GTP.

Vary Rabin8-driven Rab8A-GTP at steady OCRL. Compare ciliary PI4P,
TULP3 retention and late endosomal PI(4,5)P2. The pair holds one
Rab8A-GTP and one OCRL. Entry returns the Rab with its GTP. Each
hydrolysis conserves one lipid and forms one Pi. Ciliary OCRL
returns to the exchangeable pool, where l11_pip4k2b owns its loss.

PMID 35579278 EV2 Table 3 row 4821, 5e5 hepatocyte RAB8A copies, and
PMID 29449567 half-lives 58.7 and 54.0 h are not mapped to U or T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_inpp5b_rab8 import RabEightRecruitment
from runs.contributions.l01_inpp5e import pi4p, pip2
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l08_rabin8 import active as rab
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_pip4k2b import ocrl
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabEightOcrl(RabEightRecruitment):
    source = (
        "PMID 21378754 direct GTP-dependent binding. Affinities "
        "measured there are not used. Borrow the INPP5B and JFC1 "
        "1/(U T) capture and 0.5/T release. One Rab8A per OCRL."
    )


class CiliaryOcrl(Component):
    source = (
        "PMIDs 22543976 and 28871046 give dependence and direction. "
        "RHEA:22764 for PI(4,5)P2 5-phosphate removal. Assumed: 1 T "
        "entry after capture, 20 T ciliary residence as for INPP5E, "
        "1/(U T) activity equal to INPP5E at unit enzyme. IPIP27/Ses "
        "and transition-zone passage are lumped into entry. No "
        "Rab8A activation of catalysis is assumed. Water buffered."
    )
    pair: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    pool: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(0.05 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    enter = cycle(rate=entry * pair,
                  per_cycle=[spend(1, pair), form(1, resident), form(1, switch)],
                  publish_extent=True)
    leave = cycle(rate=exit_rate * resident, per_cycle=[spend(1, resident), form(1, pool)])
    remove = cycle(rate=activity * resident * lipid,
                   per_cycle=[spend(1, lipid), form(1, product), form(1, pi)],
                   publish_extent=True)


bound = cell.stock(cytosol, "rab8a_gtp_ocrl", U)
resident = cell.stock(cilium, "ciliary_ocrl", U)
parts: tuple[Component, ...] = (
    RabEightOcrl(first=rab, second=ocrl, pair=bound).named("l01_rab8a_ocrl_capture"),
    Access(pool=bound).named("l01_rab8a_ocrl_pair_access"),
    CiliaryOcrl(pair=bound, switch=rab, resident=resident, pool=ocrl, lipid=pip2,
                product=pi4p, pi=phosphate_c).named("l01_rab8a_ocrl_cilium"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, resident: 0 * U}
