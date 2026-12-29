"""MAR03638 RHEA:42813. Purified recombinant human ACAT1
(PMC2982893 Fig 4A, saturating cholesterol in mixed micelles)
shows oleoyl and stearoyl Km of 1.3 and 6.4 micromolar with
2.4-fold higher oleoyl Vmax. Transfer only the Vmax/Km ratio to
the shared SOAT1 low-acyl regime. Keep the same Hill response.

At matched ELOVL6 supply compare SCD5 desaturation, ELOVL3 and
cholesteryl oleate formation as accessible CES1 increases. Count
one C18:0 chain per ester. Esterification returns CoA, hydrolysis
returns free stearate to ACSL1 and free sterol to the ER.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_soat1_c16 import SterolStorage, active, cholesterol, coa, ces1
from runs.contributions.l05_stearate import acid, stearoyl
from runs.contributions.l02_ces1 import SterolEsterRelease
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StearateStorage(SterolStorage):
    source = "Scale the 2/(U T) oleoyl coefficient by the measured dilute ratio 1.3/(6.4 * 2.4)."


class StearateReturn(SterolEsterRelease):
    source = "Assume common CES1 accessibility and 0.5/(U T) dilute hydrolysis for C18 esters."


ester = cell.stock(cytosol, "er_cholesteryl_stearate", U)
parts: tuple[Component, ...] = (
    StearateStorage(enzyme=active, sterol=cholesterol, donor=stearoyl, ester=ester, coa=coa,
                    activity=(2 * 1.3 / (6.4 * 2.4)) / (U * T)),
    StearateReturn(active=ces1, substrate=ester, sterol=cholesterol, fatty=acid),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
