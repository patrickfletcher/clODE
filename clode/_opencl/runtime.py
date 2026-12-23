from __future__ import annotations

from dataclasses import dataclass, field
import logging
from typing import Any
import warnings

from clode.runtime import CLDeviceType, CLVendor
from clode.runtime.selection import RuntimeSelection

from .errors import DoublePrecisionNotSupportedError, OpenCLDependencyError

try:
    import pyopencl as cl
except (ImportError, OSError):
    cl = None

try:
    import pyopencl.characterize as cl_characterize
except (ImportError, OSError):
    cl_characterize = None


LOGGER = logging.getLogger(__name__)


def _source_build_cache_support(device: Any) -> bool | None:
    if cl_characterize is None:
        return None
    try:
        return cl_characterize.has_src_build_cache(device)
    except Exception:
        return None


def _require_opencl_binding() -> Any:
    if cl is None:
        raise OpenCLDependencyError(
            "pyopencl is required for clODE's OpenCL runtime. Install pyopencl into the active environment or reinstall clode with its default dependencies."
        )
    return cl


def _matches_device_type(device: Any, device_type: CLDeviceType | None) -> bool:
    if device_type is None:
        return True
    device_type_value = int(device_type)
    if device_type_value in {
        int(CLDeviceType.DEVICE_TYPE_DEFAULT),
        int(CLDeviceType.DEVICE_TYPE_ALL),
    }:
        return True
    return bool(int(device.type) & device_type_value)


def _matches_vendor(device: Any, vendor: CLVendor | None) -> bool:
    if vendor is None or int(vendor) == int(CLVendor.VENDOR_ANY):
        return True
    vendor_text = str(device.vendor).lower()
    vendor_map = {
        int(CLVendor.VENDOR_NVIDIA): ("nvidia",),
        int(CLVendor.VENDOR_AMD): ("amd", "advanced micro devices"),
        int(CLVendor.VENDOR_INTEL): ("intel",),
    }
    return any(token in vendor_text for token in vendor_map.get(int(vendor), ()))


def _device_priority(device: Any) -> int:
    device_type_value = int(getattr(device, "type", 0))
    if device_type_value & int(CLDeviceType.DEVICE_TYPE_GPU):
        return 0
    if device_type_value & int(CLDeviceType.DEVICE_TYPE_ACCELERATOR):
        return 1
    if device_type_value & int(CLDeviceType.DEVICE_TYPE_DEFAULT):
        return 2
    if device_type_value & int(CLDeviceType.DEVICE_TYPE_CPU):
        return 3
    if device_type_value & int(CLDeviceType.DEVICE_TYPE_CUSTOM):
        return 4
    return 5


def _is_pocl_runtime(platform: Any, device: Any) -> bool:
    haystack = " ".join(
        str(value).lower()
        for value in (
            getattr(platform, "name", ""),
            getattr(platform, "vendor", ""),
            getattr(device, "name", ""),
            getattr(device, "vendor", ""),
        )
    )
    return "portable computing language" in haystack or "pocl" in haystack


def _selection_sort_key(
    platform_id: int,
    device_id: int,
    platform: Any,
    device: Any,
) -> tuple[int, int, int, int]:
    return (
        _device_priority(device),
        1 if _is_pocl_runtime(platform, device) else 0,
        platform_id,
        device_id,
    )


def _select_matching_device(
    platforms: list[Any],
    device_type: CLDeviceType | None,
    vendor: CLVendor | None,
) -> tuple[object, object, int, int]:
    candidates: list[tuple[int, int, object, object]] = []

    for selected_platform_id, platform in enumerate(platforms):
        for selected_device_id, device in enumerate(platform.get_devices()):
            if not _matches_device_type(device, device_type):
                continue
            if not _matches_vendor(device, vendor):
                continue
            candidates.append((selected_platform_id, selected_device_id, platform, device))

    if not candidates:
        raise ValueError("No matching OpenCL device found")

    selected_platform_id, selected_device_id, platform, device = min(
        candidates,
        key=lambda candidate: _selection_sort_key(
            candidate[0],
            candidate[1],
            candidate[2],
            candidate[3],
        ),
    )
    return platform, device, selected_platform_id, selected_device_id


@dataclass(slots=True)
class OpenCLRuntime:
    context: object
    queue: object
    platform: object
    device: object
    platform_id: int
    device_id: int
    program_cache: object = field(init=False, repr=False)
    struct_cache: dict[str, tuple[object, str]] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        from .program_cache import ProgramCache

        if (
            getattr(self.device, "driver_version", "") == "7.2"
            and _is_pocl_runtime(self.platform, self.device)
            and _matches_device_type(self.device, CLDeviceType.DEVICE_TYPE_CPU)
        ):
            warnings.warn(
                "Incorrect adaptive ensemble end times and summary means have been "
                "observed on PoCL 7.2 CPUs, even with completed solver status. "
                "Use a validated runtime such as PoCL 5.0 (see the installation guide).",
                RuntimeWarning,
                stacklevel=3,
            )
        self.program_cache = ProgramCache()
        self.struct_cache = {}

    @classmethod
    def create(
        cls,
        device_type: CLDeviceType | None = None,
        vendor: CLVendor | None = None,
        platform_id: int | None = None,
        device_id: int | None = None,
    ) -> OpenCLRuntime:
        LOGGER.debug(
            "Selecting OpenCL runtime with device_type=%s vendor=%s platform_id=%s device_id=%s",
            device_type,
            vendor,
            platform_id,
            device_id,
        )
        opencl_binding = _require_opencl_binding()
        platforms = opencl_binding.get_platforms()

        if platform_id is not None:
            if device_type is not None:
                raise ValueError("Cannot specify device_type when platform_id is specified")
            if vendor is not None:
                raise ValueError("Cannot specify vendor when platform_id is specified")
            if device_id is None:
                raise ValueError("Must specify device_id when platform_id is specified")
            try:
                platform = platforms[platform_id]
            except IndexError as exc:
                raise ValueError(f"Invalid platform_id: {platform_id}") from exc
            devices = platform.get_devices()
            try:
                device = devices[device_id]
            except IndexError as exc:
                raise ValueError(f"Invalid device_id {device_id} for platform {platform_id}") from exc
            return cls._from_selected_device(platform, device, platform_id, device_id)

        if device_id is not None:
            raise ValueError("Must specify platform_id when specifying device_id")

        platform, device, selected_platform_id, selected_device_id = _select_matching_device(
            platforms,
            device_type,
            vendor,
        )
        return cls._from_selected_device(
            platform,
            device,
            selected_platform_id,
            selected_device_id,
        )

    @classmethod
    def from_selection(
        cls,
        runtime_selection: RuntimeSelection | None,
    ) -> OpenCLRuntime:
        if runtime_selection is None:
            raise ValueError("OpenCL execution requires runtime selection metadata")

        if runtime_selection.platform_id is not None:
            return cls.create(
                platform_id=runtime_selection.platform_id,
                device_id=runtime_selection.device_id,
            )

        return cls.create(
            device_type=(
                CLDeviceType.DEVICE_TYPE_DEFAULT
                if runtime_selection.device_type is None
                else runtime_selection.device_type
            ),
            vendor=(
                CLVendor.VENDOR_ANY
                if runtime_selection.vendor is None
                else runtime_selection.vendor
            ),
        )

    @classmethod
    def _from_selected_device(
        cls,
        platform: object,
        device: object,
        platform_id: int,
        device_id: int,
    ) -> OpenCLRuntime:
        opencl_binding = _require_opencl_binding()
        context = opencl_binding.Context(devices=[device])
        queue = opencl_binding.CommandQueue(context)
        runtime = cls(context, queue, platform, device, platform_id, device_id)
        LOGGER.info("Selected OpenCL runtime: %s", runtime.describe())
        LOGGER.debug(
            "PyOpenCL source-build cache support for selected device: %s",
            _source_build_cache_support(device),
        )
        return runtime

    def get_double_support(self) -> bool:
        extensions = str(getattr(self.device, "extensions", "")).lower().split()
        return (
            "cl_khr_fp64" in extensions
            or "cl_amd_fp64" in extensions
            or int(getattr(self.device, "double_fp_config", 0)) != 0
        )

    def describe(self) -> str:
        platform_name = str(getattr(self.platform, "name", "unknown platform"))
        device_name = str(getattr(self.device, "name", "unknown device"))
        return (
            f"platform_id={self.platform_id} ({platform_name}), "
            f"device_id={self.device_id} ({device_name})"
        )

    def get_max_memory_alloc_size(self) -> int:
        return int(self.device.max_mem_alloc_size)

    def get_device_cl_version(self) -> str:
        return str(self.device.version)

    def require_double_precision(self) -> None:
        if not self.get_double_support():
            raise DoublePrecisionNotSupportedError(str(self.device.name))
