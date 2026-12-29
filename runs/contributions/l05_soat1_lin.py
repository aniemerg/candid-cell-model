"""MAR03673 RHEA:42797. Keep the ER-face proxy of l01_soat1.
P35610 PMID 11294643 supports preference for cis-9 donors but
does not set the rate for the cis-9,12 diene here. Assume half
the dilute oleoyl coefficient. Count one C18:2 and one sterol per
ester. Compare FADS2 and CPT1 substrate as CES1 releases free
linoleate, which needs ACSL1 reactivation before either route.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_soat1_c16 import SterolStorage, active, cholesterol, coa, ces1
from runs.contributions.l03_linoleate_cpt import acid, acyl
from runs.contributions.l02_ces1 import SterolEsterRelease
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LinoleateStorage(SterolStorage):
    source = "Borrow SOAT1 Hill response and assume 1/(U T) acyl transfer at sterol saturation."


class LinoleateRelease(SterolEsterRelease):
    source = "Borrow 0.5/(U T) C18 ester hydrolysis and common CES1 accessibility."


ester = cell.stock(cytosol, "er_cholesteryl_linoleate", U)
parts: tuple[Component, ...] = (
    LinoleateStorage(enzyme=active, sterol=cholesterol, donor=acyl, ester=ester,
                     coa=coa, activity=1 / (U * T)),
    LinoleateRelease(active=ces1, substrate=ester, sterol=cholesterol, fatty=acid),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
