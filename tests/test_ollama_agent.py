from types import SimpleNamespace

import pytest

import reservoirflow as rf


class FakeOllamaClient:
    def __init__(self, responses):
        self.responses = iter(responses)
        self.requests = []

    def chat(self, **kwargs):
        self.requests.append(kwargs)
        return next(self.responses)


def test_basic_ollama_agent_dispatches_tools_and_returns_final_answer():
    toolbox = rf.agents.tools.Toolbox()
    client = FakeOllamaClient(
        [
            SimpleNamespace(
                message=SimpleNamespace(
                    content="",
                    tool_calls=[
                        SimpleNamespace(
                            function=SimpleNamespace(
                                name="create_single_phase_fluid",
                                arguments={"mu": 0.5, "B": 1},
                            )
                        )
                    ],
                )
            ),
            SimpleNamespace(
                message=SimpleNamespace(content="Fluid created.", tool_calls=[])
            ),
        ]
    )
    agent = rf.agents.BasicOllamaAgent(
        model="test-model",
        client=client,
        tools=toolbox.tools,
        system_prompt="Use ReservoirFlow tools as needed.",
    )

    answer = agent.run("Create a single-phase fluid.")

    assert answer == "Fluid created."
    assert len(client.requests) == 2
    first_request = client.requests[0]
    assert first_request["model"] == "test-model"
    assert first_request["messages"][0]["role"] == "system"
    assert first_request["tools"][0] is toolbox.tools["create_single_phase_fluid"]
    assert first_request["tools"][0].__doc__.startswith(
        "Create a single-phase fluid."
    )
    assert "mu" in first_request["tools"][0].__annotations__

    second_messages = client.requests[1]["messages"]
    assert second_messages[-1]["role"] == "tool"
    assert second_messages[-1]["name"] == "create_single_phase_fluid"
    assert '"fluid_id"' in second_messages[-1]["content"]


def test_basic_ollama_agent_enforces_tool_call_limit():
    toolbox = rf.agents.tools.Toolbox()
    tool_call = SimpleNamespace(
        function=SimpleNamespace(
            name="create_single_phase_fluid",
            arguments={"mu": 0.5, "B": 1},
        )
    )
    client = FakeOllamaClient(
        [
            SimpleNamespace(
                message=SimpleNamespace(
                    content="",
                    tool_calls=[tool_call],
                )
            ),
            SimpleNamespace(
                message=SimpleNamespace(content="", tool_calls=[tool_call])
            ),
        ]
    )
    agent = rf.agents.BasicOllamaAgent(
        model="test-model",
        client=client,
        tools=toolbox.tools,
        max_tool_calls=1,
    )

    with pytest.raises(RuntimeError, match="exceeded the limit"):
        agent.run("Create two fluids.")

    assert len(toolbox._fluids) == 1


def test_basic_ollama_agent_requires_tool_names_to_match_functions():
    def create_fluid(mu: float):
        """Create a fluid."""

    with pytest.raises(ValueError, match="must match function name"):
        rf.agents.BasicOllamaAgent(
            model="test-model",
            client=FakeOllamaClient([]),
            tools={"fluid": create_fluid},
        )
