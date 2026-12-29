"""Compare matrix METTL17 loading with equal iron and added CISD1 apo sites.

Count protomer sites in preformed outer-membrane dimers. Apo + holo is
fixed. Each holo site accounts for two Fe and two inorganic sulfur units
already spent by early ISC assembly. There is no further free-iron debit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_niaufx import small
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitoNeetMaturation(Component):
    source = (
        "Q9NZ45 rows 724764-5 IDA, 724756 IPI. PMC11126956 human cell "
        "evidence for mitochondrial dependence of cytosol-facing [2Fe-2S] "
        "maturation. Assume a transferable ISC equivalent per site. "
        "Lump export, carrier exchange and insertion without identifying "
        "the exported species as an intact cluster. Omit redistribution "
        "after loading over this short pulse. At 2 U cluster supply set "
        "loading time 1 T to match l01_niaufx late processing. Shared "
        "precursor access belongs to l12_mocs1."
    )
    precursor: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    insert = cycle(rate=encounter * precursor * apo,
                   per_cycle=[spend(1, precursor), spend(1, apo), form(1, holo)],
                   publish_extent=True)


# Count sites on the cytosolic face of the mitochondrial outer membrane.
apo = cell.stock(cytosol, "outer_membrane_cisd1_apo", U)
holo = cell.stock(cytosol, "outer_membrane_cisd1_holo", U)
maturation = MitoNeetMaturation(precursor=small, apo=apo, holo=holo)
parts: tuple[Component, ...] = (maturation,)
start: dict[Stock, Quantity] = {apo: 0 * U, holo: 0 * U}
