"""MAR04683 chemistry with directly characterized cytosolic ALDH1.

Compare matrix glutamine consumption after a phenylacetaldehyde pulse
with and without ACSM2B, holding ALDH1A1 positive and retinal negligible.
One aromatic group persists through free acid, adenylate, thioester
and either conjugate. One NADH per oxidation. PPi minus AMP release
counts occupied ACSM2B. No transfer of cytosolic CoA or NADH.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_acsm3 as ref
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldh1a1 import RetinalOxidationA1, active
from runs.contributions.l10_glyatl1 import donor
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AromaticOxidation(RetinalOxidationA1):
    source = (
        "Klyosov 1996 via JECFA Food Additives Series 50 Table 3, human "
        "cytosolic ALDH1 apparent Km 5500 nM at assumed 10 µM/U. Assign "
        "to ALDH1A1 with inherited NAD midpoint and assumed maximum 1/T. "
        "Water and protons buffered. No class 3 activity inferred."
    )


class AcidDelivery(Component):
    source = (
        "Reactome R-HSA-177157 requires matrix acid. Represent net delivery "
        "under trapping conditions at assumed 0.1/T, slower than activation "
        "at unit inputs. Transport mechanism unresolved."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    passage = parameter(0.1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=passage * outside, publish_total=True)


class PhenylActivation(ref.BranchedActivation):
    source = (
        "Q68CK6 human ACSM2B phenylacetate activity 29 nmol/min/mg. "
        "Borrow ACSM3 two-stage law (1 T per step at 3 U ATP and unit "
        "acid and CoA) without converting specific activity to site rate."
    )


aldehyde = cell.stock(cytosol, "phenylacetaldehyde", U)
acid = cell.stock(cytosol, "phenylacetate", U)
local = cell.stock(matrix, "phenylacetate", U)
enzyme = cell.stock(matrix, "active_acsm2b", U)
held = cell.stock(matrix, "acsm2b_phenylacetyl_amp", U)
parts: tuple[Component, ...] = (
    AromaticOxidation(enzyme=active, aldehyde=aldehyde, acid=acid, nad=nad, nadh=nadh,
                      km=0.55 * U),
    AcidDelivery(outside=acid, inside=local),
    PhenylActivation(active=enzyme, acid=local, intermediate=held, free=ref.coa,
                     product=donor, atp=ref.atp_m, amp=ref.amp, ppi=ref.ppi),
    Access(pool=enzyme).named("acsm2b_access"),
    synthesis(enzyme, 0 * U / T, source="Conditional hepatic expression pulse."),
    degradation(enzyme, 0.05 / T, source="Borrow free ACSM1 lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (aldehyde, acid, local, enzyme, held)}
