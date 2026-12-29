"""PMID 18854160, LRAP35a links MRCK and MYO18A during lamellar
actomyosin organization. Choose the beta kinase and assume mobile
MYO18A exchanges between Golgi and lamella. Use the existing active
kinase pulse. Select the adaptor-associated branch without repeating
the CDC42 gate for cortical substrate phosphorylation.

Compare GOLPH3 linkage and cortical myosin phosphorylation as
LRAP35a varies. Each state after docking holds one kinase and one
adaptor. Both ternaries contain one MYO18A unit. Hold one phosphate
in the final complex during this short pulse, without specifying
the modified residue or a mechanical output.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_golph3 import linker, Access, GolgiLink
from runs.contributions.l12_mrckb import active, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LamellarTransfer(Component):
    source = (
        "Assume one intracomplex phosphorylation in 1 T at 1 U ATP, "
        "matching effective cortical MRCK at unit inputs. Retain kinase "
        "and substrate together. Protons buffered. Use GOLPH3 reversible "
        "assembly 1/(U T), 0.5/T for both preceding steps."
    )
    assembled: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * assembled * atp,
                 per_cycle=[move(1, assembled, marked), move(1, atp, adp)], publish_extent=True)


adaptor, pair, complexed, marked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_lrap35a", "lrap35a_mrckb", "lrap35a_mrckb_myo18a", "lrap35a_mrckb_myo18a_p",
))
parts: tuple[Component, ...] = (
    GolgiLink(first=adaptor, second=active, pair=pair).named("lrap35a_kinase"),
    GolgiLink(first=pair, second=linker, pair=complexed).named("lrap35a_linker"),
    LamellarTransfer(assembled=complexed, marked=marked, atp=atp_c, adp=adp_c),
    *(Access(pool=s).named("lrap35a_" + label + "_access") for s, label in (
        (active, "mrckb"), (linker, "myo18a"), (pair, "pair"), (complexed, "complex"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
