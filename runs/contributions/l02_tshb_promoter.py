"""Is the LHX3a-sensitive increment to TSHB limited by PIT1?

Mol Endocrinol 13:2212 (1999), human 293 cells with a mouse
TSHβ reporter, supports synergy of human LHX3a but not LHX3b
with Pit-1. Transfer direction only to a permissive human thyrotrope.
Use the existing TSHB element as a whole promoter unit. Assume
activation and THRB repression states exclude each other over this
pulse without claiming overlapping DNA sites. Order PIT1 then
LHX3a for bookkeeping. Neither a soluble dimer nor a basal effect
is required. Use productive messages after implicit processing and
export, and fold-competent ER chains after implicit translocation,
glycosylation and folding. No hormone receptor input in this cell.

Vary LHX3a at fixed PIT1, 0.001 U total promoter and positive CGA.
Compare NCOR1 recruitment, translated TSHB and granule loading.
Add single and joint occupancy to free and THRB states for sites.
Each joint state retains both factors. One completed translation
supplies one beta in free or dimer stages through secretion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_tshb import states
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_rbpms import ReporterBinding, ReporterOutput
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_thrb_sumo3 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class ThyrotropeContact(BAF45Binding):
    source = "Assume 1 T contact formation at unit LHX3a and 2 T residence as for THRB."


class ThyrotropeOutput(ReporterOutput):
    source = "Use existing 0.001 U promoter weight convention for the synergistic increment."


pit, lhx, single, joint = nuclear = tuple(cell.stock(nucleus, name, U) for name in (
    "available_pou1f1", "available_lhx3a", "tshb_pit1", "tshb_pit1_lhx3a",
))
message, inactive, busy = cyt = tuple(cell.stock(cytosol, name, U) for name in (
    "tshb_mrna", "tshb_inactive", "tshb_ribosomes",
))
parts: tuple[Component, ...] = (
    ReporterBinding(free=pit, vacant=site, bound=single, opened=ac.opened,
                    closed=ac.closed).named("tshb_pit_contact"),
    ThyrotropeContact(scaffold=single, partner=lhx, assembled=joint),
    ThyrotropeOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=joint, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("tshb_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=states[0]).named("translate_tshb"),
    *(Access(pool=s).named("tshb_access_" + name) for s, name in (
        (pit, "pit1"), (lhx, "lhx3a"), (site, "vacant"), (single, "single"),
    )),
    *(synthesis(s, 0 * U/T, source="Optional nuclear factor supply.") for s in (pit, lhx)),
    *(degradation(s, 0.05/T, source="Assume free lifetime ten promoter contacts.") for s in (pit, lhx)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cyt)}
