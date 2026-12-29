"""PMID 23848194 supports WDR46-dependent nucleolar recruitment after
division. PMID 17130237 links nucleolin to Pol I transcription and
chromatin traversal. Assume exchange between granular and transcription
regions and a facilitated traversal step before a representative CMP
addition. WDR46 is a localization signal, not a DNA-bound cofactor.

Follow only returning PRMT5 product. No methylation requirement is
inferred for other nucleolin. Compare 47S and CTP use as scaffold
availability varies. Count both nuclear states and cytosolic methylation
intermediates in nucleolin totals. Use 1 T import, 1 T capture at
unit scaffold and 2 T residence. At unit localized nucleolin borrow
the suggested 0.5/T Pol I diversion, keeping the same polymerase
through nucleotide incorporation and release."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import flow
from runs.contributions.l05_nucleolin import di
from runs.contributions.l05_pol1_step import productive, waiting


class NucleolarReturn(Component):
    source = __doc__
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    transport = parameter(1 / T, nonnegative=True)
    localization = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    traversal = parameter(0.5 / (U * T), nonnegative=True)
    enter = flow(source=cargo, target=mobile, rate=transport * cargo)
    retain = flow(source=mobile, target=local, rate=localization * mobile * scaffold)
    leave = flow(source=local, target=mobile, rate=release * local)
    pass_chromatin = flow(source=productive, target=waiting,
                          rate=traversal * local * productive, publish_total=True)


mobile = cell.stock(nucleus, "mobile_nuclear_nucleolin_sdma", U)
local = cell.stock(nucleus, "nucleolar_nucleolin_sdma", U)
scaffold = cell.stock(nucleus, "nucleolar_wdr46", U)
reaction = NucleolarReturn(
    mobile=mobile,
    local=local,
    scaffold=scaffold,
    cargo=di,
    productive=productive,
    waiting=waiting,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    mobile: 0 * U,
    local: 0 * U,
    scaffold: 1 * U,
}
