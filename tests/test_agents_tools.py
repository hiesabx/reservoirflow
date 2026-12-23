from pathlib import Path

import pytest

import reservoirflow as rf


def test_show_grid_renders_image():
    tools = rf.agents.tools.Toolbox()
    grid = tools.tools["create_regular_cartesian_grid"](
        nx=2,
        ny=1,
        nz=1,
        dx=100,
        dy=100,
        dz=10,
        kx=100,
        phi=0.2,
    )

    result = tools.tools["show_grid"](grid_id=grid["grid_id"])
    image_path = Path(result["image_path"])
    try:
        assert result["grid_id"] == grid["grid_id"]
        assert image_path.is_file()
        assert image_path.stat().st_size > 0
    finally:
        image_path.unlink(missing_ok=True)


def test_toolbox_creates_compiles_and_runs_model():
    tools = rf.agents.tools.Toolbox()
    fluid = tools.tools["create_single_phase_fluid"](mu=0.5, B=1)
    grid = tools.tools["create_regular_cartesian_grid"](
        nx=2,
        ny=1,
        nz=1,
        dx=100,
        dy=100,
        dz=10,
        kx=100,
        phi=0.2,
    )
    model = tools.tools["create_model"](
        grid_id=grid["grid_id"], fluid_id=fluid["fluid_id"], pi=3000
    )

    tools.tools["set_boundaries"](
        model_id=model["model_id"],
        boundaries=[
            {"cell_id": 0, "condition": "pressure", "value": 3000},
            {"cell_id": 3, "condition": "rate", "value": 0},
        ],
    )
    compiled = tools.tools["compile_model"](model_id=model["model_id"])
    run = tools.tools["run_model"](
        model_id=model["model_id"], nsteps=1, check_MB=False
    )

    assert compiled["method"] == "FdmSolution"
    assert run["timesteps"] == 1


def test_toolbox_rejects_unknown_object_ids():
    tools = rf.agents.tools.Toolbox()

    with pytest.raises(ValueError, match="Unknown grid ID"):
        tools.create_model("missing-grid", "missing-fluid", pi=3000)
