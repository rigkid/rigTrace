#include "rigTrace.h"

#include "core/pack/PackRegistry.h"

#include <memory>
#include <spdlog/spdlog.h>

namespace rigkit {

rigTrace::rigTrace() : IPack("rigTrace") {}

bool rigTrace::init() {
	spdlog::info("[rigTrace] init");
	return true;
}

void rigTrace::setup() {
	spdlog::info("[rigTrace] setup");
}

} // namespace rigkit

namespace {
struct rigTraceRegistrar {
	rigTraceRegistrar() {
		rigkit::PackRegistry::instance().addFactory("rigTrace", []() {
			return std::shared_ptr<rigkit::IPack>(std::make_shared<rigkit::rigTrace>());
		});
	}
};
static rigTraceRegistrar rigTrace_auto_reg;
} // namespace
