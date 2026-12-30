"""Typer CLI application entrypoint for `nkl` and `nuklain`.

Developed with Google Antigravity by Marek Basler — Biozentrum, University of Basel (https://www.biozentrum.unibas.ch/basler)
"""

from __future__ import annotations

import typer

from nuklain import ATTRIBUTION, __version__
from nuklain.cli.auto_typer import mount_tool_command
from nuklain.cli.commands_core import RESERVED_CLI_NAMES, register_core_commands
from nuklain.registry.loader import ToolRegistry, get_default_registry


def _version_callback(value: bool) -> None:
    """Print version and attribution string when `--version` is requested."""
    if value:
        typer.echo(f"NuklAIn {__version__} — {ATTRIBUTION}")
        raise typer.Exit()


def create_app(registry: ToolRegistry | None = None) -> typer.Typer:
    """Construct the root `Typer` CLI application with core + dynamic tool commands."""
    active_registry = registry or get_default_registry()
    app = typer.Typer(
        name="nkl",
        help="NuklAIn — deterministic sequence manipulation, cloning, and Fred AI workbench.",
        epilog=ATTRIBUTION,
        no_args_is_help=True,
    )

    @app.callback()
    def _root(
        version: bool = typer.Option(
            False,
            "--version",
            "-V",
            callback=_version_callback,
            is_eager=True,
            help="Show NuklAIn version and exit.",
        ),
    ) -> None:
        """Root callback handling global options."""
        _ = version

    register_core_commands(app, active_registry)

    for entry in active_registry.list_entries():
        cli_name = entry.spec.manifest.cli_name
        if cli_name in RESERVED_CLI_NAMES:
            continue
        mount_tool_command(app, entry.spec, registry=active_registry, name=cli_name)

    return app


def main() -> None:
    """CLI console script entrypoint for `nkl` and `nuklain`."""
    app = create_app()
    app()
