Examples
========

Each notebook loads the real sample datasets under ``examples/data/``,
checks every computation on hand-built shapes with a known answer, then runs
it on the three pilot regions. Every notebook page below includes an
interactive map built with `fancymaps <https://github.com/GeomaticsCaminosUPM/fancymaps>`_
and opened on that notebook's topic.

Interactive map
----------------

A single self-contained HTML file built by
:func:`footprint_attributes.visualization.build_map` with fancymaps (see
``docs/docs_maps_and_plots.py``). It uses this package's own
:func:`~footprint_attributes.shape.shape` and
:func:`~footprint_attributes.position.position`. Requires the ``visualization``
extra: ``pip install "footprint-attributes[visualization]"``.

Switch dataset with the dropdown. Each topic shows one concept: block
position, the shape index and the norm metrics (EC8, ASCE 7, GNDT-II, CSCR 2010,
NTC 23), building sizes, eccentricity and slenderness. Basic lengths
L1, L2, a1, a2, b and c are drawn as grey arrows on light-grey buildings, with
tick boxes to switch each one. The Plots tab shows the norm charts with limit
lines. Click a building for its popup, and use "All columns" for every value.

.. raw:: html

   <iframe src="_static/maps/index.html" width="100%" height="640" style="border:1px solid #cbd5e0;border-radius:6px;" loading="lazy"></iframe>

Build it yourself against this repo's own pilot-region datasets with
``examples/generate_interactive_map.py``, or against your own footprints
with :func:`footprint_attributes.visualization.build_map` directly.

Static maps
-----------

Every static map and plot in these docs is generated from the same
pilot-region footprints by ``docs/docs_maps_and_plots.py`` (see
:doc:`concepts` and :doc:`formulas` for all of them). Two examples: the
contact forces behind ``blockPosition`` and the convex-hull setback
pieces behind the shape indices, drawn on real buildings:

.. image:: maps/detail_contact_forces.jpg
   :width: 100%
   :alt: Close-up map with per-wall contact forces

.. image:: maps/detail_convex_hull.jpg
   :width: 100%
   :alt: Close-up map with convex hulls and setback pieces

Notebooks
---------

.. toctree::
   :maxdepth: 1

   examples/direction.ipynb
   examples/position.ipynb
   examples/shape.ipynb
   examples/building_sizes.ipynb
   examples/run.ipynb
