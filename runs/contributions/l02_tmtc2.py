"""Q8N394, RHEA:17377. PMID 28973932 and Mol Cell Proteomics
PII S1535947626000551 support distinct E-cadherin repeat sites.
Represent a B-strand opportunity for TMTC2 and a G-strand opportunity
for TMTC3. Neither reaction blocks the other. Each consumes one
Dol-P-Man and returns one carrier. Both singly marked and the doubly
marked forms converge at the first CK2 step. After convergence use
transfer extents for retained mannose. No adhesion gain inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_cdh1_ck2 as tail
from runs.contributions import l06_tmtc3 as t3
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_pigb import MannoseTransfer, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "er_active_tmtc2", U)
single = cell.stock(cytosol, "er_procdh1_b_oman_0p", U)
both = cell.stock(cytosol, "er_procdh1_bg_oman_0p", U)
# Borrow matched dilute TMTC3 transfer rates and CK2 opportunity for
# all glycoforms. l06_tmtc3 already allocates the bare precursor.
parts: tuple[Component, ...] = (
    t3.TailAccess(substrate=single).named("cdh1_b_access"),
    t3.TailAccess(substrate=t3.marked).named("cdh1_g_access"),
    *(MannoseTransfer(active=enzyme, donor=donor, carrier=dol_p,
                      target_site=before, product=after).named(name)
      for name, enzyme, before, after in (
          ("cdh1_b", active, tail.bare, single),
          ("cdh1_g_to_bg", active, t3.marked, both),
          ("cdh1_b_to_bg", t3.active, single, both),
      )),
    *(tail.CadherinTailTransfer(kinase=tail.active, before=state, after=tail.mono,
                               atp=atp_c, adp=adp_c).named(name)
      for name, state in (("cdh1_b_tail", single), ("cdh1_bg_tail", both))),
    synthesis(active, 0.1 * U / T, source="Assume balanced 1 U ER supply."),
    degradation(active, 0.1 / T, source="Borrow TMTC3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, single: 0 * U, both: 0 * U}
