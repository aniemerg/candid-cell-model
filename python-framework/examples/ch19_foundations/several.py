"""Two authors, two adjustable fractions. When do the equations have one answer?"""

from cellmodel import Cell, Component, Variable, balance, compose, parameter, reads_variable, run


class Complement(Component):
    source = "One author's relation between two fractions."

    mine: Variable = reads_variable()
    other: Variable = reads_variable()

    relation = balance(mine, 1 - other)


class Equal(Component):
    source = "A third relation: the two fractions are equal."

    left: Variable = reads_variable()
    right: Variable = reads_variable()

    relation = balance(left, right)


class Fixed(Component):
    source = "An imposed value."

    fraction: Variable = reads_variable()

    value = parameter(1)

    relation = balance(fraction, value)


class Product(Component):
    source = "A relation that is not linear in the unknowns."

    left: Variable = reads_variable()
    right: Variable = reads_variable()

    area = parameter(0.25)

    relation = balance(left * right, area)


fractions = Cell("fractions", source="Two adjustable fractions between zero and one.")
a = fractions.variable("a", low=0, high=1)
b = fractions.variable("b", low=0, high=1)

first = Complement(mine=a, other=b).named("first")  # a = 1 − b
second = Complement(mine=b, other=a).named("second")  # b = 1 − a

two_authors = run(compose(fractions, first, second), label="a = 1 − b and b = 1 − a")

with_equal = two_authors.with_model(
    compose(fractions, first, second, Equal(left=a, right=b)), label="add a = b"
)
both_one = two_authors.with_model(
    compose(
        fractions,
        first,
        second,
        Fixed(fraction=a).named("a_is_one"),
        Fixed(fraction=b).named("b_is_one"),
    ),
    label="impose a = b = 1",
)
with_product = two_authors.with_model(
    compose(fractions, first, second, Product(left=a, right=b)), label="add a × b = ¼"
)
