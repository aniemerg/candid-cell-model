"""A teaching run with two caps. One is free. One is already inside dynactin."""

from .inventory import Cap, Holder, Inventory, Protein

p1 = Protein("p1", "P47756")
p2 = Protein("p2", "P52907")
c1 = Cap("c1", contains=(p1, p2))  # the object in the chapter's block

c2 = Cap(
    "c2",
    contains=(Protein("p3", "P47756"), Protein("p4", "P52907")),
    holder=Holder.INCORPORATED,
)

one_free_one_incorporated = Inventory(caps=(c1, c2), loose=(Protein("p5", "P47756"),))
