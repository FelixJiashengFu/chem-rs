from types import SimpleNamespace

import pytest

from chem_rs import _patches


@pytest.fixture
def upstreams(monkeypatch):
    modules = {}

    def import_module(name):
        upstream = name.removeprefix("chem_rs.")
        result = modules.get(upstream, ModuleNotFoundError(name=upstream))
        if isinstance(result, Exception):
            raise result
        return result

    monkeypatch.setattr(_patches, "import_module", import_module)
    return modules


def test_group_skips_absent_upstreams_and_pairs_install_with_uninstall(upstreams):
    calls = []
    for name in ("a", "b"):
        upstreams[name] = SimpleNamespace(
            install=lambda name=name: calls.append(f"install {name}"),
            uninstall=lambda name=name: calls.append(f"uninstall {name}"),
        )
    group = _patches.PatchGroup(("a", "missing", "b"))

    group.uninstall()
    assert group.install() == ["a", "b"]
    assert group.install() == ["a", "b"]
    group.uninstall()
    group.uninstall()

    assert calls == ["install a", "install b", "uninstall b", "uninstall a"]


@pytest.mark.parametrize("error", [
    ModuleNotFoundError(name="transitive_dependency"),
    ImportError("cannot import an expected symbol"),
])
def test_group_checks_all_imports_before_patching(upstreams, error):
    calls = []
    upstreams["available"] = SimpleNamespace(install=lambda: calls.append("installed"))
    upstreams["broken"] = error
    group = _patches.PatchGroup(("available", "broken"))

    with pytest.raises(type(error)) as raised:
        group.install()

    assert raised.value is error
    assert calls == []


def test_failed_install_restores_only_new_attempts(upstreams):
    active = set()

    def module(name, fail=False):
        def install():
            active.add(name)
            if fail:
                raise RuntimeError("patch failed partway")

        return SimpleNamespace(install=install, uninstall=lambda: active.remove(name))

    group = _patches.PatchGroup(("first", "second", "third"))
    upstreams["first"] = module("first")
    assert group.install() == ["first"]

    upstreams.update(second=module("second"), third=module("third", fail=True))
    with pytest.raises(RuntimeError, match="patch failed partway"):
        group.install()
    assert active == {"first"}

    upstreams["third"] = module("third")
    assert group.install() == ["first", "second", "third"]
    group.uninstall()
    assert not active


def test_group_retries_incomplete_cleanup_before_reinstalling(upstreams):
    calls = []

    def uninstall():
        calls.append("uninstall")
        if calls.count("uninstall") == 1:
            raise RuntimeError("uninstall failed")

    upstreams["one"] = SimpleNamespace(install=lambda: calls.append("install"), uninstall=uninstall)
    group = _patches.PatchGroup(("one",))
    assert group.install() == ["one"]

    with pytest.raises(RuntimeError, match="uninstall failed"):
        group.uninstall()

    assert group.install() == ["one"]
    assert calls == ["install", "uninstall", "uninstall", "install"]
