"""Finite pyrimidine exchange links headgroup activation to matrix RNA.

R03 Q96CQ1 rows 603206 and 603209 (IDA). PMID 25320081 Fig 4B and
Fig 6, human SLC25A36 proteoliposomes. Internal CMP supports CTP entry,
and uniport was weak. Choose 1:1 net exchange under a matrix CTP sink,
omitting uniport, competing nucleotides and electrogenic costs. The
reported 0.02/min CTP self-exchange rate is assay specific and is not
used as a CMP counterexchange rate.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l06_st6galnac2 import cytosolic_cmp as cmp_c


class MatrixPyrimidineSupply(Component):
    source = (
        "Model one cytidine incorporation per eligible nascent RNA end, "
        "assuming POLRMT availability and buffered other substrates. "
        "Choose nominal 1 T exchange and incorporation times at unit stocks "
        "and a shared 2/T cytosolic CTP ceiling. No transcript identity."
    )
    carrier: Stock = reads_amount(U)
    # P52815, PMID 22003127. Free human MRPL12 binds POLRMT
    # and stimulates transcription in vitro. Test that effect at
    # extension alone, without assigning it to ribosome-bound L12.
    # Assume one contact, 1 T encounter at unit concentration,
    # 2 T residence and a hypothetical twofold enhancement while
    # occupied. Neither the stoichiometry nor rate ratio is fitted.
    accessory: Stock = reads_amount(U)
    stimulated: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    outside_ctp: Stock = reads_amount(U)
    inside_ctp: Stock = reads_amount(U)
    outside_cmp: Stock = reads_amount(U)
    inside_cmp: Stock = reads_amount(U)
    ends: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(outside_ctp, capacity=ceiling * outside_ctp, grant=proportional)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    swap = cycle(
        rate=transport * carrier * outside_ctp * inside_cmp,
        per_cycle=[spend(1, outside_ctp), spend(1, inside_cmp),
                   form(1, inside_ctp), form(1, outside_cmp)],
        publish_extent=True,
    )
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    occupancy = cycle(rate=on * accessory * polymerase,
                      per_cycle=[spend(1, accessory), spend(1, polymerase), form(1, stimulated)])
    release = cycle(rate=off * stimulated,
                    per_cycle=[spend(1, stimulated), form(1, accessory), form(1, polymerase)])
    add = cycle(
        rate=activity * (polymerase + 2 * stimulated) * inside_ctp * ends,
        per_cycle=[spend(1, inside_ctp), spend(1, ends), form(1, extended), form(1, diphosphate)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_slc25a36", U)
polrmt = cell.stock(matrix, "active_polrmt", U)
ctp_m = cell.stock(matrix, "ctp", U)
cmp_m = cell.stock(matrix, "cmp", U)
ends = cell.stock(matrix, "rna_ends_awaiting_c", U)
extended = cell.stock(matrix, "rna_ends_plus_c", U)
# At fixed CTP and free promoter, pulse nonribosomal MRPL12.
# Complex retains one POLRMT away from LSP initiation and
# free enzyme decay. Access for POLRMT is in l03_lsp.
mrpl12 = cell.stock(matrix, "nonribosomal_mrpl12", U)
occupied = cell.stock(matrix, "polrmt_mrpl12", U)
route = MatrixPyrimidineSupply(accessory=mrpl12, stimulated=occupied,
                               carrier=active, polymerase=polrmt, outside_ctp=ctp,
                               inside_ctp=ctp_m, outside_cmp=cmp_c, inside_cmp=cmp_m,
                               ends=ends, extended=extended, diphosphate=ppi)


class PolrmtExpression(Component):
    source = (
        "Reactome R-HSA-1592243, PMID 19951946. Resolve nuclear output, "
        "cytosolic translation and matrix delivery. Assign 0.01 U of "
        "the background Pol II weight, as for the MNT reporter, with "
        "promoter regulation implicit. Pool processing and export at "
        "half the single-stage 1/T rate. Borrow MRPS10 import kinetics."
    )
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    weight = parameter(0.01 * U, nonnegative=True)
    maturation = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.7 / T, nonnegative=True)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=nuclear,
        rate=ac.elongation.turnover * productive * weight / (actb + aldh2 + 1 * U),
        publish_total=True,
    )
    export = flow(source=nuclear, target=message, rate=maturation * nuclear)
    deliver = flow(source=precursor, target=active, rate=transfer * precursor, publish_total=True)


nuclear = cell.stock(nucleus, "polrmt_pre_mrna", U)
message = cell.stock(cytosol, "polrmt_mrna", U)
inactive = cell.stock(cytosol, "polrmt_inactive_message", U)
engaged = cell.stock(cytosol, "polrmt_ribosomes", U)
precursor = cell.stock(cytosol, "polrmt_precursor", U)
expression = PolrmtExpression(
    productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    nuclear=nuclear, message=message, precursor=precursor, active=polrmt,
)
translation = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=precursor,
).named("translate_polrmt")
decay = tr.MessageDecay(message=message, inactive=inactive).named("polrmt_decay")
parts: tuple[Component, ...] = (
    route, expression, translation, decay,
    # Free MRPL12 is drawn by POLRMT and by its loss in l03_mrpl12_import,
    # which also supplies it from a cytosolic precursor.
    Access(pool=mrpl12).named("nonribosomal_mrpl12_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced carrier arrival at 1 U."),
    degradation(active, 0.05 / T, source="Illustrative 20 T carrier lifetime."),
    degradation(polrmt, 0.05 / T, source="Retain 20 T POLRMT lifetime with explicit replacement."),
)
# Pre-existing polymerase can decline while new transcripts mature.
start: dict[Stock, Quantity] = {active: 1 * U, polrmt: 1 * U, ctp_m: 0 * U, cmp_m: 1 * U, ends: 1 * U, extended: 0 * U, nuclear: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U, precursor: 0 * U}
start.update({mrpl12: 0.1 * U, occupied: 0 * U})


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l03_slc25a36_active_access"),
)
