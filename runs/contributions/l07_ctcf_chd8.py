"""R-HSA-9944419. CHD8 recruitment to a CTCF-bound H19 boundary.

PMID 16949368 supports CHD8 interaction with CTCF and H19 occupancy.
Select CHD8 only. Use a supplied unmethylated, binding-competent H19
cohort. Do not extrapolate CHD8 binding to SINEs or assign an ATP cost
or a downstream allele-specific expression rate to occupancy.

At equal CTCF input, compare 0 and 0.001 U responsive H19 boundaries.
CHD8 capture retains CTCF until the motor leaves, limiting competition
with ChAHP at shared repeats. Bound CHD8 is unavailable for long-linker
and FAM124B capture. Both occupied states reserve one CTCF and one H19
site. Only recruited reserves a motor.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_chahp import ctcf
from runs.contributions.l07_chd8 import chd8
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class H19Contact(BAF45Binding):
    source = "Borrow competing repeat encounter 1/(U T) and 2 T residence for both steps."


site = cell.stock(nucleus, "accessible_h19_ctcf_site", U)
bound = cell.stock(nucleus, "h19_ctcf", U)
recruited = cell.stock(nucleus, "h19_ctcf_chd8", U)
parts: tuple[Component, ...] = (
    H19Contact(scaffold=site, partner=ctcf, assembled=bound).named("h19_ctcf_capture"),
    RemodelerAccess(pool=bound).named("h19_ctcf_access"),
    H19Contact(scaffold=bound, partner=chd8, assembled=recruited).named("h19_chd8_capture"),
)
start: dict[Stock, Quantity] = {site: 0 * U, bound: 0 * U, recruited: 0 * U}
