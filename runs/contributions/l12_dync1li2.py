"""UPB-O43237-Q14204. LIC2 competes with LIC1 for dynein heavy chain.

PMID 29420470 (Lee et al. 2018, Nat Commun 9:986; structures, binding
and motility assays). A conserved C-terminal helix of the light
intermediate chain binds dynein-dynactin effectors and is needed for
processive motility, so a heavy chain needs a LIC to be useful to
BICD2, Hook or Spindly. PMID 36071160 (Chaaban and Carter 2022,
Nature; dynein-dynactin on microtubules) places the LIC on the heavy
chain in the assembled motor. LIC1 and LIC2 do not mix in one motor
(Tynan et al. 2000, J Biol Chem 275:32769, from memory, not re-read).

l12_dync1h1 selected LIC1 only. Add LIC2 as the alternative occupant
with the same assembly law. A heavy chain paired with LIC2 is taken
from LIC1 pairing, and two LIC2 halves with one accessory set finish
a motor that joins the same free dynein of l11_dynactin, since the
effector helix is shared by both chains. LIC2 supply can therefore
rescue motor output when LIC1 is short, and a surplus of either chain
ties up heavy chain in unpaired halves.

LIC2 is a supplied input, absent by default. Compare completed dynein
and BICD2 cargo arrival across LIC1 to LIC2 ratios at fixed heavy
chain and accessory sets. Isoform-specific cargo, such as the LIC1
contact with pericentrin, is not modeled. A nucleotide on LIC2 is not
tracked, unlike the GDP of l12_dync1li1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dynactin import dynein
from runs.contributions.l12_dync1h1 import MotorAssembly, heavy, partners
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LicTwoAssembly(MotorAssembly):
    source = (
        "PMID 29420470 and PMID 36071160, qualitative. No rate or "
        "affinity was taken from them. Equal heavy chain affinity "
        "for LIC1 and LIC2 is assumed: the l12_dync1h1 values of 1 T "
        "unit encounter, 2 T escape and 1/(U² T) completion from two "
        "identical halves and one accessory set."
    )


lic2 = cell.stock(cytosol, "available_dync1li2", U)
half2 = cell.stock(cytosol, "dync1h1_lic2", U)
parts: tuple[Component, ...] = (
    LicTwoAssembly(heavy=heavy, lic=lic2, half=half2, partners=partners,
                   motor=dynein).named("l12_dync1li2_assembly"),
    Access(pool=lic2).named("l12_available_dync1li2_access"),
    synthesis(lic2, 0 * U / T, source="Optional LIC2 input with the de novo dynein cohort."),
    degradation(lic2, 0.1 / T,
                source="Assumed 10 T lifetime of unassembled LIC2, borrowed from apo LIC1."),
)
# Each half counts one heavy chain and one LIC2. A motor from this route
# counts two of each. Measured hepatocyte values (PMID 35579278: DYNC1LI2
# 1.11e5 and DYNC1H1 2.89e5 copies per cell. PMID 29449567: 48.7 and
# 55.9 h, and 86.7 and 89.4 h) are whole-cell totals, mostly assembled.
# As in l12_dync1h1 they set no free subunit amount in U or rate in T.
start: dict[Stock, Quantity] = {lic2: 0 * U, half2: 0 * U}


# DYNC1LI2 (UniProt O43237, GO:0045504) supplies the cytosol pool read by LicTwoAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "DYNC1LI2", lic2, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
