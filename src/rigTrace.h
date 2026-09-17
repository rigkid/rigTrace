#pragma once

#include "core/pack/IPack.h"

namespace rigkit {

/**
 * @brief First-party raster-to-path tracing library.
 * @details CODE pack. Filters then classify / fit. No Potrace.
 */
class rigTrace : public IPack {
  public:
	rigTrace();
	bool init() override;
	void setup() override;
};

} // namespace rigkit
