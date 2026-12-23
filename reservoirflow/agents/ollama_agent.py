"""A small Ollama chat agent that can call ReservoirFlow tools."""

import json
from collections.abc import Callable, Mapping
from typing import Any

from reservoirflow.agents.tools import Toolbox


class BasicOllamaAgent:
    """Run an Ollama chat model with ReservoirFlow tool calling.

    Parameters
    ----------
    model : str
        Name of a locally available Ollama model that supports tools.
    client : object, optional
        Ollama-compatible client. If omitted, ``ollama.Client`` is created
        when the agent is initialized.
    tools : dict[str, Callable], optional
        Mapping from tool names to functions. Function signatures and
        Google-style docstrings are used by Ollama to create schemas.
        Defaults to the ReservoirFlow tools.
    system_prompt : str, optional
        Optional system message prepended to each run.
    max_tool_calls : int, optional
        Maximum number of tool calls allowed per run. Defaults to 10.

    Notes
    -----
    Install the ``ollama`` Python package and run the Ollama service to use
    the default client. A compatible client can instead be injected for
    testing or custom Ollama deployments.
    """

    def __init__(
        self,
        model: str,
        client=None,
        tools: dict[str, Callable[..., Any]] | None = None,
        system_prompt: str | None = None,
        max_tool_calls: int = 10,
    ):
        if not isinstance(model, str) or not model:
            raise ValueError("model must be a non-empty string.")
        if max_tool_calls < 1:
            raise ValueError("max_tool_calls must be at least 1.")
        if tools is not None and not isinstance(tools, dict):
            raise TypeError("tools must be a dictionary mapping names to functions.")

        if client is None:
            try:
                from ollama import Client
            except ImportError as exc:
                raise ImportError(
                    "BasicOllamaAgent requires the optional 'ollama' package. "
                    "Install it with 'pip install ollama'."
                ) from exc
            client = Client()

        self.model = model
        self.client = client
        self.toolbox = Toolbox() if tools is None else None
        self.tools = self.toolbox.tools if self.toolbox is not None else tools
        for name, function in self.tools.items():
            if not callable(function):
                raise TypeError(f"Tool '{name}' must be callable.")
            if function.__name__ != name:
                raise ValueError(
                    f"Tool key '{name}' must match function name "
                    f"'{function.__name__}'."
                )
        self.system_prompt = system_prompt
        self.max_tool_calls = max_tool_calls

    def run(self, prompt: str) -> str:
        """Send a prompt to Ollama, execute tool calls, and return its answer."""
        if not isinstance(prompt, str) or not prompt:
            raise ValueError("prompt must be a non-empty string.")

        messages = []
        if self.system_prompt:
            messages.append({"role": "system", "content": self.system_prompt})
        messages.append({"role": "user", "content": prompt})
        tool_call_count = 0

        while True:
            response = self.client.chat(
                model=self.model,
                messages=messages,
                tools=list(self.tools.values()),
            )
            assistant_message = _get_field(response, "message")
            tool_calls = _get_field(assistant_message, "tool_calls", []) or []
            if not tool_calls:
                return _get_field(assistant_message, "content", "") or ""

            messages.append(assistant_message)
            for tool_call in tool_calls:
                if tool_call_count >= self.max_tool_calls:
                    raise RuntimeError(
                        f"Agent exceeded the limit of {self.max_tool_calls} tool calls."
                    )
                function = _get_field(tool_call, "function")
                name = _get_field(function, "name")
                arguments = _get_field(function, "arguments", {})
                if not isinstance(arguments, Mapping):
                    raise TypeError("Ollama tool-call arguments must be an object.")

                try:
                    tool = self.tools[name]
                except KeyError as exc:
                    raise ValueError(f"Unknown tool requested by Ollama: {name}") from exc
                result = tool(**dict(arguments))
                messages.append(
                    {
                        "role": "tool",
                        "name": name,
                        "content": json.dumps(result),
                    }
                )
                tool_call_count += 1


def _get_field(value, name: str, default=None):
    if isinstance(value, Mapping):
        return value.get(name, default)
    return getattr(value, name, default)


__all__ = ["BasicOllamaAgent"]
