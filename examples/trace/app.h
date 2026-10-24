#pragma once
#include "core/U_core.h"
#include "packs/rigTrace/src/TraceStack.h"

class TraceApp : public rigkit::IApp {
  public:
	void setup() override;
	void update(float dt) override;
	void draw() override {}

	const rigkit::trace::TraceStack& stack() const { return m_stack; }

  private:
	rigkit::trace::TraceStack m_stack;
	int m_frames = 0;
	bool m_capture = false;
};
