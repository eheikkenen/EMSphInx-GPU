#include "portability/worker_placement.hpp"
#include <windows.h>
#include <vector>

namespace emsphinx {

WorkerPlacement WorkerPlacement::detect() {
	// A single affinity mask cannot describe multiple processor groups.
	if(GetActiveProcessorGroupCount() != 1) return {};
	const HANDLE process = GetCurrentProcess();
	DWORD_PTR allowed, system;
	if(!GetProcessAffinityMask(process, &allowed, &system) || !allowed) return {};

	// Keep an existing CPU Set policy in control. Older systems do not
	// expose this API, but still support processor affinity masks.
	using GetSets = BOOL (WINAPI *)(HANDLE, PULONG, ULONG, PULONG);
	auto getSets = reinterpret_cast<GetSets>(GetProcAddress(GetModuleHandleW(L"kernel32.dll"), "GetProcessDefaultCpuSets"));
	ULONG count = 0;
	if(getSets && (!getSets(process, nullptr, 0, &count) || count)) return {};

	DWORD bytes = 0;
	GetLogicalProcessorInformation(nullptr, &bytes);
	using Info = SYSTEM_LOGICAL_PROCESSOR_INFORMATION;
	if(!bytes || bytes % sizeof(Info)) return {};
	std::vector<Info> records(bytes / sizeof(Info));
	if(!GetLogicalProcessorInformation(records.data(), &bytes)) return {};

	WorkerPlacement result;
	for(std::size_t i = 0; i < bytes / sizeof(Info); ++i) {
		if(records[i].Relationship == RelationProcessorCore)
			result.addCore(records[i].ProcessorMask, allowed);
	}
	// A process already limited to one logical processor per core needs
	// no further restriction, but its core count still guides sizing.
	if(result.mask == allowed) result.mask = 0;
	return result;
}

void WorkerPlacement::apply(std::uintptr_t mask) {
	// Let Windows balance workers across the selected cores. If the process
	// affinity changed during setup, a failed request leaves scheduling alone.
	if(mask) SetThreadAffinityMask(GetCurrentThread(), mask);
}

} // namespace emsphinx
