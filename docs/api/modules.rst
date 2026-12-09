Module index
============

Every ``crevice`` submodule is listed here and documented from its docstrings.
A build check (``docs/_ext/crevice_docs.py``) fails the documentation build if a
submodule is added to or removed from the package without updating this list.

Many modules are internal building blocks. The supported entry points are
summarised in the :doc:`Python API <index>`. ``crevice.__main__`` (which runs the
CLI on import) is deliberately excluded.

.. autosummary::
   :toctree: generated

   crevice._kernels
   crevice._portable_paths
   crevice._script_paths
   crevice.adaptive_channel
   crevice.analysis
   crevice.analysis_report
   crevice.analysis_scene_templates
   crevice.analysis_viewers
   crevice.benchmarks
   crevice.cast_segments
   crevice.cavities
   crevice.cavity_obstacles
   crevice.cavity_reports
   crevice.cavity_selection
   crevice.cavity_trajectory
   crevice.channel_exits
   crevice.channels
   crevice.cli
   crevice.config
   crevice.connectivity
   crevice.ensemble
   crevice.examples
   crevice.figures
   crevice.fingerprint
   crevice.geometry
   crevice.global_route
   crevice.grid
   crevice.grid_guard
   crevice.hydration
   crevice.hydration_export
   crevice.hydration_extensions
   crevice.hydration_trajectory
   crevice.hydration_workflow
   crevice.interaction_analysis
   crevice.interaction_chemistry
   crevice.io
   crevice.mdinput
   crevice.ml
   crevice.mmcif
   crevice.models
   crevice.networks
   crevice.outputs
   crevice.parser
   crevice.paths
   crevice.pdb
   crevice.permeation
   crevice.permeation_cli
   crevice.presentation
   crevice.progress
   crevice.radii
   crevice.region_comparison
   crevice.region_definition
   crevice.region_review
   crevice.regional_volume
   crevice.residue_dynamics
   crevice.residue_evidence
   crevice.residue_interactions
   crevice.residue_viewers
   crevice.residues
   crevice.rolling
   crevice.schemas
   crevice.sections
   crevice.sensitivity
   crevice.spatial
   crevice.static_suite
   crevice.static_workflow
   crevice.tracking
   crevice.trajectory
   crevice.uncertainty
   crevice.viewer
   crevice.voids
   crevice.volume_export
   crevice.water_density
   crevice.water_membership
