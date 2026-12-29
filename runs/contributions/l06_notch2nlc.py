"""Reactome R-HSA-9925720. Human NOTCH2NL study PMC5986104,
GRCh38 short C form with downstream initiation and no canonical
signal peptide. Preserve a separate message and initiation budget.
Merge completed chains with short A as functional equivalents. Thus
l06_notch2nla.new, outside and held include short A plus short C in
this scenario. Equal release and receptor effects are assumptions.
Count C-specific production by translation extent before pooling.
No contribution to the signal-bearing B cohort.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_notch2nla as short, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


message, inactive, engaged = (cell.stock(cytosol, "notch2nlc_" + key, U)
                              for key in ("message", "short_tail", "engaged"))
# Use the same 1/(U T) loading and 1/T completion as A. The effective
# input includes only messages competent for the downstream start.
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("notch2nlc_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=short.new).named("translate_notch2nlc"),
)
start: dict[Stock, Quantity] = {message: 0 * U, inactive: 0 * U, engaged: 0 * U}
