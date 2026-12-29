"""Q96ES7. SGF29-mediated retention of human SAGA at H3K4me3.

PMC3160252 human Tudor binding and human chromatin recruitment
evidence. Count one reader in each KAT2A or KAT2B SAGA. Extra
incomplete complexes must obtain a reader from the same finite
supply before joining the existing active inventory. Assume stable
incorporation over the pulse, with eventual turnover of intact enzyme.

Compare 0 and 1 U extra reader at matched incomplete cores and donor.
Bound SAGA protects one K4me3 from competing readers and erasers.
Retain the reader-mark contact during K9 acetylation on accessible
neighboring tails. Count K4me3 once including both occupied forms,
and K9ac versus CoA one for one. No second K4me2 gain while docked.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l07_saga as s
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pcaf import pcaf
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class CompleteSaga(Component):
    source = "Assume recruitment at 1/(U T) matching ncBAF assembly. No activity assigned to incomplete cores."
    reader: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=k * reader * core, per_cycle=[move(1, core, enzyme), spend(1, reader)])


class SgfContact(BAF45Binding):
    source = "Assume 1/(U T) capture and 2 T residence for either reader-bearing SAGA."


class RetainedWriter(Component):
    source = "Borrow the twofold upper recruitment gain at 4 U K4me2 for fully engaged K4me3 readers."
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gain = parameter(2, nonnegative=True)
    write = cycle(rate=gain * s.writer.activity * enzyme * donor * tail,
                  per_cycle=[move(1, donor, coa), move(1, tail, product)], publish_extent=True)


reader = cell.stock(nucleus, "free_sgf29", U)
start: dict[Stock, Quantity] = {reader: 0 * U}
parts: tuple[Component, ...] = (RemodelerAccess(pool=reader).named("sgf29_access"),)
for label, enzyme in (("kat2a", s.saga), ("kat2b", pcaf)):
    core = cell.stock(nucleus, label + "_saga_without_sgf29", U)
    held = cell.stock(nucleus, label + "_saga_sgf29_k4me3", U)
    start.update({core: 0 * U, held: 0 * U})
    parts += (
        CompleteSaga(reader=reader, core=core, enzyme=enzyme).named(label + "_sgf29"),
        SgfContact(scaffold=enzyme, partner=me3, assembled=held).named(label + "_me3"),
        RetainedWriter(enzyme=held, donor=s.acetyl_coa, coa=s.coa,
                       tail=s.k9_free, product=s.k9_ac).named(label + "_me3_k9"),
    )
