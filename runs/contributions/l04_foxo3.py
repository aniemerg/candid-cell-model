"""Reversible FOXO3 exclusion modulates a catalase expression cohort.

CPX-1147 Description (physical evidence) supports YWHAZ-assisted export
of phosphorylated FOXO3. Track one regulatory unit of each partner per
complex without inferring (0) copy counts. Assume phosphorylation for
capture and dephosphorylation on return are fast and upstream energy
buffered. Omit differential degradation to isolate redistribution of a
closed FOXO3 cohort. The exported pair returns both partners in one step.

Cardiomyocyte promoter and transcript data (PMC2662055) motivate positive
regulation of catalase. Borrow the sign, without specifying a cell lineage.
Model a small CAT share of the existing background Pol II completions,
at most 1% when all transcriptional weight is background. Assume half
response at 0.5 U available FOXO3. With 1/T transcript loss and a maximum
of 1 U/T background output, use 0.01 U CAT RNA for half of a possible
doubling of existing basal supply. Translation, tetramer assembly and
targeting remain implicit in that same source. All units illustrative.
"""
from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, external, flow, form,
    parameter, reads_amount, reads_flow, spend,
)
from runs import accessibility as ac
from runs.contributions import l05_catalase as cat, transcription as tx
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import Synthesis


class FoxoShuttle(Component):
    source = "CPX-1147. Assume export and return on a 1 T scale at unit partner availability."
    nuclear: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    recovery = parameter(1 / T, nonnegative=True)
    export = cycle(
        rate=capture * nuclear * carrier,
        per_cycle=[spend(1, nuclear), spend(1, carrier), form(1, bound)],
    )
    release = cycle(
        rate=recovery * bound,
        per_cycle=[spend(1, bound), form(1, nuclear), form(1, carrier)],
    )


class CatalaseResponse(Component):
    source = "PMC2662055. Track inducible CAT RNA separately from the basal input."
    nuclear: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    supply: Flow = reads_flow(U / T)
    fraction = parameter(0.01, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    transcribe = flow(
        source=external("implicit_nucleotides"), target=message,
        rate=ac.elongation.turnover * productive * (fraction * (1 * U)) / (actb + aldh2 + 1 * U)
        * nuclear / (nuclear + 0.5 * U), publish_total=True,
    )
    lose = flow(source=message, target=external("rna_fragments"), rate=turnover * message)
    induce = control(target=supply, replace=supply.baseline * (1 + message / (message + 0.01 * U)))


foxo3 = cell.stock(nucleus, "available_foxo3", U)
ywhaz = cell.stock(nucleus, "available_ywhaz", U)
bound = cell.stock(cytosol, "exported_foxo3_ywhaz", U)
message = cell.stock(nucleus, "inducible_cat_rna", U)
shuttle = FoxoShuttle(nuclear=foxo3, carrier=ywhaz, bound=bound)
cat_supply, = (part for part in cat.parts if isinstance(part, Synthesis) and part.protein.key == cat.tetramer.key)
response = CatalaseResponse(
    nuclear=foxo3, productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
    message=message, supply=cat_supply.produce,
)
# Return with YWHAZ here and MK5 marking in l11_foxo3_s215 both draw on the exported pair.
parts: tuple[Component, ...] = (shuttle, response, Access(pool=bound).named("exported_foxo3_ywhaz_access"))
start: dict[Stock, Quantity] = {foxo3: 1 * U, ywhaz: 1 * U, bound: 0 * U, message: 0 * U}
