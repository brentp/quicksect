Quicksect
=========

.. image:: https://img.shields.io/badge/install%20with-bioconda-brightgreen.png
    :target: http://bioconda.github.io/recipes/quicksect/README.html

Description
-----------


Quicksect is a fast python / cython implementation of interval search based on the pure python version in 
`bx-python <http://bx-python.trac.bx.psu.edu/>`__ 
I pulled it out, optimized and converted to cython and James Taylor has incoporated it back into bx-python
with his improvements.

I have brought this project back from the dead because I want a fast, simple, no-dependencies Interval
tree.


License is MIT.

Installation
------------

    pip install quicksect

or

    conda install -c bioconda quicksect

Use
---
    >>> from quicksect import IntervalNode, Interval, IntervalTree

Most common use will be via IntervalTree:

    >>> tree = IntervalTree()
    >>> tree.add(23, 45)
    >>> tree.add(55, 66)
    >>> tree.search(46, 47)
    []
    >>> tree.search(44, 56)
    [Interval(55, 66), Interval(23, 45)]

    >>> tree.insert(Interval(88, 444))
    >>> res = tree.find(Interval(99, 100))
    >>> res
    [Interval(88, 444)]
    >>> res[0].start, res[0].end
    (88, 444)

Thats pretty much everything you need to know about the tree.

Endpoints and Migration
-----------------------

``search``, ``find`` and ``intersect`` treat the stored interval and the query
as closed ranges: a stored interval is returned when ``interval.start <= end``
and ``interval.end >= start``. Ranges that only touch at one coordinate
therefore match. The examples below assume well-formed, nonempty stored and
query ranges (``start < end``).

    >>> touch = IntervalTree()
    >>> touch.add(10, 20)
    >>> touch.search(5, 10)
    [Interval(10, 20)]
    >>> touch.search(20, 25)
    [Interval(10, 20)]
    >>> touch.search(21, 25)
    []

In issue #8, bx-python's ``find(5, 10)`` on a stored ``(10, 20)`` was reported
to return ``[]``, i.e. half-open treatment; this is a difference in endpoint
convention. To migrate nonempty half-open ``[start, end)`` ranges with integer
coordinates, store ``end - 1`` and query with ``end - 1``, then add 1 back to
each result end:

    >>> def add_half_open(tree, start, end):
    ...     tree.add(start, end - 1)

    >>> def search_half_open(tree, start, end):
    ...     found = tree.search(start, end - 1)
    ...     return sorted((i.start, i.end + 1) for i in found)

    >>> half = IntervalTree()
    >>> add_half_open(half, 10, 20)
    >>> search_half_open(half, 5, 10)
    []
    >>> search_half_open(half, 20, 25)
    []
    >>> search_half_open(half, 5, 11)
    [(10, 20)]
    >>> search_half_open(half, 19, 25)
    [(10, 20)]

    >>> single = IntervalTree()
    >>> add_half_open(single, 5, 6)
    >>> single.search(5, 5)
    [Interval(5, 5)]
    >>> search_half_open(single, 5, 6)
    [(5, 6)]
    >>> search_half_open(single, 4, 5)
    []
    >>> search_half_open(single, 6, 7)
    []

This recipe applies only to integer coordinates: ``end - 1`` is the last
included coordinate only for whole numbers, so do not use it with fractional
values such as ``[0.25, 0.75)``; the integer-typed API can silently truncate
them and return wrong results. It also requires nonempty ranges
(``start < end``), since an empty half-open range cannot be converted this
way. The smallest valid range, ``[n, n + 1)``, maps to the closed range
``(n, n)``. It covers ``search``, ``find`` and ``intersect`` only, not
``left`` or ``right``.


Test
----

$ python setup.py test

Low-Level
+++++++++

In some cases, users may want to utilize the lower-level interface that accesses
the nodes of the tree:

    >>> inter = IntervalNode(Interval(22, 33))
    >>> inter = inter.insert(Interval(44, 55))
    >>> inter.intersect(24, 26)
    [Interval(22, 33)]

    >>> inter.left(Interval(34, 35), n=1)
    [Interval(22, 33)]

    >>> inter.right(Interval(34, 35), n=1)
    [Interval(44, 55)]
