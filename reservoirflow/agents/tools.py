"""Simple, in-process tools for AI agents using ReservoirFlow.

Each :class:`Toolbox` owns its own objects, so separate agent sessions do
not share simulation state.
"""

import tempfile
from pathlib import Path
from uuid import uuid4

from reservoirflow import fluids, grids, models
from reservoirflow.utils.pyvista import get_grid_plotter, get_model_plotter


class Toolbox:
    """A session-scoped collection of callable ReservoirFlow agent tools.

    Tool handlers return JSON-serializable dictionaries. The actual
    ReservoirFlow objects remain local to this toolbox and are referenced
    by IDs in later calls.

    The ``tools`` attribute maps tool names directly to bound methods.
    Their signatures and Google-style docstrings provide the tool schemas
    to compatible agent clients. Create one toolbox per agent conversation
    to keep simulation state isolated.

    Examples
    --------
    >>> import reservoirflow as rf
    >>> tools = rf.agents.tools.Toolbox()
    >>> tools.tools["create_single_phase_fluid"](mu=0.5, B=1)
    """

    def __init__(self):
        self._objects = {}

        self.tools = {
            "create_single_phase_fluid": self.create_single_phase_fluid,
            "create_regular_cartesian_grid": self.create_regular_cartesian_grid,
            "create_model": self.create_model,
            "set_well": self.set_well,
            "set_boundaries": self.set_boundaries,
            "compile_model": self.compile_model,
            "run_model": self.run_model,
            "show_grid": self.show_grid,
            "show_model": self.show_model,
        }

    def create_single_phase_fluid(
        self,
        mu: float = 1,
        B: float = 1,
        rho: float = 0,
        comp: float = 0,
        unit: str = "field",
        dtype: str = "double",
    ) -> str:
        """Create a single-phase fluid.

        Args:
            mu: Fluid viscosity.
            B: Fluid formation volume factor.
            rho: Fluid density.
            comp: Fluid compressibility.
            unit: Unit system: field, metric, or lab.
            dtype: Numeric data type.
        """
        fluid = fluids.SinglePhaseFluid(
            mu=mu, B=B, rho=rho, comp=comp, unit=unit, dtype=dtype
        )
        fluid_id = self._new_id("fluid")
        self._objects[fluid_id] = fluid
        return fluid

    def create_regular_cartesian_grid(
        self,
        nx: int = 7,
        ny: int = 7,
        nz: int = 3,
        dx: float = 100,
        dy: float = 100,
        dz: float = 100,
        kx: float | None = 1,
        ky: float | None = 1,
        kz: float | None = 1,
        phi: float | None = 0.2,
        unit: str = "field",
        dtype: str = "double",
    ) -> str:
        """Create a regular Cartesian reservoir grid.

        Args:
            nx: Number of cells in the x direction.
            ny: Number of cells in the y direction.
            nz: Number of cells in the z direction.
            dx: Cell length in the x direction.
            dy: Cell length in the y direction.
            dz: Cell length in the z direction.
            kx: Permeability in the x direction.
            ky: Permeability in the y direction.
            kz: Permeability in the z direction.
            phi: Grid porosity.
            unit: Unit system: field, metric, or lab.
            dtype: Numeric data type.
        """
        grid = grids.RegularCartesianGrid(
            nx=nx,
            ny=ny,
            nz=nz,
            dx=dx,
            dy=dy,
            dz=dz,
            kx=kx,
            ky=ky,
            kz=kz,
            phi=phi,
            unit=unit,
            dtype=dtype,
        )
        grid_id = self._new_id("grid")
        self._objects[grid_id] = grid
        return grid

    def create_model(
        self,
        pi: float = 3000,
        dt: float = 1,
        grid_id: str = "grid",
        fluid_id: str = "fluid",
    ) -> str:
        """Create a black-oil model.

        Args:
            pi: Initial reservoir pressure.
            dt: Simulation timestep duration.
            grid_id: ID returned by create_regular_cartesian_grid.
            fluid_id: ID returned by create_single_phase_fluid.
        """
        grid = self._get(grid_id)
        fluid = self._get(fluid_id)
        model = models.BlackOilModel(
            grid,
            fluid,
            pi=pi,
            dt=dt,
            unit=fluid.unit,
            dtype=fluid.dtype,
        )
        model_id = self._new_id("model")
        self._objects[model_id] = model
        return model

    def set_well(
        self,
        cell_id: int,
        q: float | None = 1000,
        pwf: float | None = 1000,
        r: float | None = 1,
        s: float | None = 0,
        model_id: str = "model",
    ) -> str:
        """Add or update a well in the model.

        Args:
            model_id: ID returned by create_model.
            cell_id: Reservoir cell ID for the well.
            q: Well rate.
            pwf: Bottom-hole flowing pressure.
            r: Well radius.
            s: Well skin factor.
        """
        model = self._get(model_id)
        model.set_well(cell_id=cell_id, q=q, pwf=pwf, r=r, s=s)
        return "A New well was added"

    def set_boundaries(
        self,
        boundaries: list[dict],
        model_id: str = "model",
    ) -> str:
        """Set boundary conditions on model boundary cells.

        Args:
            model_id: ID returned by create_model.
            boundaries: Boundary conditions with cell_id, condition, and value.
        """
        model = self._get(model_id)
        boundary_map = {
            item["cell_id"]: (item["condition"], item["value"]) for item in boundaries
        }
        model.set_boundaries(boundary_map)
        return "Boundaries have been set."

    def compile_model(
        self,
        model_id: str,
        stype: str = "numerical",
        method: str = "FdmSolution",
        sparse: bool = True,
    ) -> str:
        """Compile the model into a solution.

        Args:
            model_id: ID returned by create_model.
            stype: Solution type such as numerical, analytical, or neurical.
            method: Solution method such as FdmSolution.
            sparse: Whether to use sparse matrix calculations.
        """
        model = self._get(model_id)
        model.compile(stype=stype, method=method, sparse=sparse)
        return "The model has been compiled."

    def run_model(
        self,
        model_id: str,
        nsteps: int = 10,
        vectorize: bool = True,
        check_MB: bool = True,
    ) -> dict:
        """Run a compiled model for a number of timesteps.

        Args:
            model_id: ID returned by create_model.
            nsteps: Number of simulation steps to run.
            vectorize: Whether to use vectorized calculations.
            check_MB: Whether to check material balance.
        """
        model = self._get(model_id)
        if model.solution is None:
            raise ValueError(f"Model {model_id} must be compiled before it can run.")
        model.run(nsteps=nsteps, vectorize=vectorize, check_MB=check_MB)
        return {
            "model_id": model_id,
            "timesteps": model.solution.tstep,
            "simulation_time": model.solution.ctime,
        }

    def show_grid(
        self,
        label: str | None = None,
        boundary: bool = False,
        grid_id: str = "grid",
    ) -> dict:
        """Render a grid to a PNG image.

        Args:
            grid_id: ID returned by create_regular_cartesian_grid.
            label: Optional grid label, such as id or coords.
            boundary: Whether to include boundary cells in the image.
        """
        grid = self._get(grid_id)
        image_path = Path(tempfile.gettempdir()) / f"reservoirflow-{uuid4().hex}.png"
        plotter = get_grid_plotter(
            grid,
            label=label,
            boundary=boundary,
            corners=False,
            ruler=False,
            desc=False,
            title="ReservoirFlow Grid",
            cmap="Blues",
            gamma=0.7,
            n_colors=10,
            opacity=0.9,
            azimuth=45,
            elevation=40,
            zoom=1,
            static=True,
            notebook=False,
            window_size=(1200, 800),
            off_screen=True,
        )
        try:
            plotter.show(screenshot=str(image_path), auto_close=False)
        finally:
            plotter.close()
        return {"grid_id": grid_id, "image_path": str(image_path)}

    def show_model(
        self,
        prop: str = "pressures",
        model_id: str = "model",
    ) -> dict:
        """Render a model solution to a PNG image.

        Args:
            model_id: ID returned by create_model.
            prop: Model property to render: pressures or rates.
        """
        model = self._get(model_id)
        if model.solution is None:
            raise ValueError(
                f"Model {model_id} must be compiled before it can be shown."
            )
        image_path = Path(tempfile.gettempdir()) / f"reservoirflow-{uuid4().hex}.png"
        plotter, _ = get_model_plotter(
            model,
            prop=prop,
            label=None,
            boundary=False,
            wells=True,
            desc=False,
            cbar=True,
            title="ReservoirFlow",
            cmap="Blues",
            gamma=0.7,
            n_colors=10,
            opacity=0.9,
            azimuth=45,
            elevation=40,
            zoom=1,
            static=True,
            notebook=False,
            window_size=(1200, 800),
            off_screen=True,
        )
        try:
            plotter.show(screenshot=str(image_path), auto_close=False)
        finally:
            plotter.close()
        return {"model_id": model_id, "image_path": str(image_path)}

    @staticmethod
    def _new_id(kind: str) -> str:
        # return f"{kind}_{uuid4().hex}"
        return kind

    def _get(self, object_id: str):
        try:
            return self._objects[object_id]
        except KeyError as exc:
            raise ValueError(f"Unknown Object ID: {object_id}") from exc


__all__ = ["Toolbox"]

if __name__ == "__main__":
    import reservoirflow as rf

    tools = rf.agents.tools.Toolbox()
    fluid_dict = tools.tools["create_single_phase_fluid"](mu=0.5, B=1)
    print(fluid_dict)
