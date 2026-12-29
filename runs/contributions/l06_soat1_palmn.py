"""MAR03693 ER cholesteryl palmitoleate hydrolysis. At equal SCD1
supply compare PORCN and CPT1 use with accessible CES1. Each ester
holds one cholesterol and one 9Z C16:1 chain. Hydrolysis returns
free acid, requiring ACSL1 for renewed transfer. No lysosomal input.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_soat1 import SterolStorage, active, cholesterol, coa
from runs.contributions.l02_ces1 import SterolEsterRelease, active as ces1
from runs.contributions.l03_palmitoleate_return import acid, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PalmitoleateStorage(SterolStorage):
    source = (
        "P35610 PMID 32433614 favors oleoyl. Borrow l05_soat1_lin "
        "half-oleoyl activity and sterol Hill 2 behavior as an "
        "assumption for C16:1 at low combined acyl occupancy."
    )


class PalmitoleateReturn(SterolEsterRelease):
    source = (
        "Use substrate-accessible ER CES1 as in l02_ces1, retaining "
        "LIPA in lysosomes. PMC2574903 THP-1 oleate ester assays "
        "motivate conditional access only. Transfer 0.5/(U T) and "
        "assume immediate acid exchange with the cytosolic side."
    )


ester = cell.stock(cytosol, "er_cholesteryl_palmitoleate", U)
parts: tuple[Component, ...] = (
    PalmitoleateStorage(enzyme=active, sterol=cholesterol, donor=donor, ester=ester,
                        coa=coa, activity=1/(U*T)),
    PalmitoleateReturn(active=ces1, substrate=ester, sterol=cholesterol, fatty=acid),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
