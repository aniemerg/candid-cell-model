"""O95716, PMID 29125462. Endogenous Rab3D phosphorylation and
family switch-II interaction data motivate loss of GDI binding.
Consider a mature prenylated GDP cohort after escort delivery, not
a second prenylation reaction. Compare GDI2 allocation and Rab8A
extraction at matched LRRK2 with varying Rab3D. All Rab3D states
retain GDP and lipids. Only extracted retains GDI2, only marked
retains the transferred phosphate during this short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_lrrk2 import Rab8Modification, enzyme, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_gdi2 import gdi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Rab3dMark(Rab8Modification):
    source = ("Borrow Rab8A 1/(U² T) membrane transfer, assuming "
              "GDP-form accessibility and slow reset during extraction.")


class Rab3dExtraction(Component):
    source = (
        "Apply GDI2 1 T unit extraction and 5 T spontaneous return to "
        "unmarked Rab3D only. Omit DZIP1-assisted release for Rab3D."
    )
    membrane: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    extracted: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    extract = cycle(rate=capture * membrane * protein,
                    per_cycle=[move(1, membrane, extracted), spend(1, protein)], publish_extent=True)
    restore = cycle(rate=off * extracted,
                    per_cycle=[move(1, extracted, membrane), form(1, protein)])


membrane, marked, extracted = (
    cell.stock(cytosol, name, U) for name in
    ("membrane_rab3d_gdp", "phospho_rab3d_gdp", "gdi2_rab3d_gdp")
)
parts: tuple[Component, ...] = (
    Access(pool=gdi).named("rab_gdi2_access"),
    Access(pool=membrane).named("membrane_rab3d_access"),
    Rab3dMark(kinase=enzyme, available=membrane, modified=marked, donor=atp_c, spent=adp_c),
    Rab3dExtraction(membrane=membrane, protein=gdi, extracted=extracted),
)
start: dict[Stock, Quantity] = {membrane: 0 * U, marked: 0 * U, extracted: 0 * U}
