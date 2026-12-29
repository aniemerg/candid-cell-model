"""PMIDs 9822690 and 10506157. Transfer mammalian FSC1/AKAP82
dual RI/RII site A and RI-selective site B to a mature fibrous
sheath cohort. Use cilium as the flagellar compartment with
airway AKAP14 input absent. Compare cytosolic RI-alpha available
to catalytic subunits and RII-alpha retention as AKAP4 varies.

One anchor in each occupied state. Count one RI in either single
RI state, two in both_ri and one in mixed. Count one RII in a_rii and mixed.
Only free dimers are tracked here, without inferring motor output.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_akap14 import RegulatoryTransit, inside as rii, cilium
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_prkar1a import dimer
from runs.nuclear_inventory import cell


class SheathCapture(SkaPairing):
    source = (
        "Assume both sites can fill independently, one regulatory "
        "dimer each. Borrow AKAP14 encounter 1/(U T), 2 T residence "
        "and 1 T passage for RI-alpha. No relative affinity assigned."
    )


ri, site, a_ri, a_rii, b_ri, both_ri, mixed = states = tuple(cell.stock(cilium, name, U) for name in (
    "flagellar_prkar1a_dimer", "sheath_akap4", "akap4_a_ri", "akap4_a_rii",
    "akap4_b_ri", "akap4_a_ri_b_ri", "akap4_a_rii_b_ri",
))
parts: tuple[Component, ...] = (
    RegulatoryTransit(mobile=dimer, inside=ri).named("flagellar_ri_transit"),
    *(Access(pool=s).named("akap4_access_" + str(i)) for i, s in enumerate(states)),
    *(SheathCapture(first=base, second=guest, pair=product).named("akap4_" + label)
      for base, guest, product, label in (
          (site, ri, a_ri, "a_ri"), (site, rii, a_rii, "a_rii"), (site, ri, b_ri, "b_ri"),
          (a_ri, ri, both_ri, "b_after_ri"), (a_rii, ri, mixed, "b_after_rii"),
          (b_ri, ri, both_ri, "a_ri_after_b"), (b_ri, rii, mixed, "a_rii_after_b"),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
