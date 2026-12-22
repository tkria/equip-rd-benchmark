"""Figure contracts, style and panels for the iteration-3 manuscript and decks.

The plotting code reads only source-data tables whose schemas are declared in
:mod:`equip_rd.figures.contracts`. Mock tables (for the planning deck) and real tables (from the
pipeline) satisfy the same contracts, so swapping one for the other changes the input path only.
A source-data directory carrying ``MOCK_MANIFEST.json`` is always rendered with a watermark.
"""
