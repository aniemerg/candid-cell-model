"""PMID 24567387 Fig 4. Cardiomyocyte ERK1/2 association and
plasma membrane phospho-ERK localization motivate a resting muscle
comparison only. Assume a Cav3-rich membrane with available patches,
represented on the cytosolic face. One exposed CAVIN1 anchor per
MURC docking site, not the stoichiometry of an entire caveola.
Supply muscle CAVIN4 with mobile PTRF instead of the adipocyte
CAVIN2 pulse. Resolve retention of active ERK2 only. At equal
phospho-ERK2 compare free kinase reaching DUSP6 and nuclear import.
Count two phosphates per held kinase. Both occupied states contain
one mobile PTRF equivalent and one CAVIN4. No turnover during docking.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_cavin2 import mobile
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp7 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuscleContact(CapPartner):
    source = "Assume 1 T docking at unit partner and 2 T residence as in the CAVIN2 patch."


murc = cell.stock(cytosol, "available_cavin4", U)
patch = cell.stock(cytosol, "caveolar_cavin1_cavin4", U)
held = cell.stock(cytosol, "caveolar_cavin1_cavin4_pp_erk2", U)
parts: tuple[Component, ...] = (
    Access(pool=mobile).named("mobile_ptrf_access"),
    Access(pool=patch).named("murc_patch_access"),
    MuscleContact(cap=mobile, partner=murc, occupied=patch, association=1 / (U * T)).named("murc_docking"),
    MuscleContact(cap=patch, partner=active, occupied=held, association=1 / (U * T)).named("murc_erk2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (murc, patch, held)}
