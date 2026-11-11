#include "app.h"

#include "core/RigKitEngine.h"
#include "core/pack/MPack.h"
#include "packs/rigComponent/src/rigComponent.h"
#include "packs/rigImGui/src/ImGuiPanel.h"
#include "packs/rigImGui/src/MWindow.h"
#include "packs/rigImGui/src/Mui.h"
#include "packs/rigImGui/src/rigImGui.h"
#include "packs/rigPlotFinders/src/rigPlotFinders.h"
#include "packs/rigTrace/src/Trace.h"
#include "packs/rigTrace/src/rigTrace.h"
#include "rendering/U_gladGlfw.h"

#include <algorithm>
#include <cstdlib>
#include <imgui.h>
#include <spdlog/spdlog.h>
#include <string>
#include <vector>

namespace {

rig::pixel::Raster makeScene() {
	rig::pixel::Raster img;
	img.width = 96;
	img.height = 96;
	img.rgba.assign(static_cast<size_t>(96 * 96 * 4), 255);
	auto put = [&](int x, int y, unsigned char r, unsigned char g, unsigned char b) {
		if (x < 0 || y < 0 || x >= img.width || y >= img.height) {
			return;
		}
		unsigned char* p = img.rgba.data() + static_cast<size_t>((y * img.width + x) * 4);
		p[0] = r;
		p[1] = g;
		p[2] = b;
		p[3] = 255;
	};
	for (int y = 18; y < 54; ++y) {
		for (int x = 14; x < 50; ++x) {
			put(x, y, 200, 40, 40);
		}
	}
	const float cx = 68.f;
	const float cy = 62.f;
	const float rad = 16.f;
	for (int y = 40; y < 86; ++y) {
		for (int x = 48; x < 90; ++x) {
			const float dx = static_cast<float>(x) + 0.5f - cx;
			const float dy = static_cast<float>(y) + 0.5f - cy;
			if (dx * dx + dy * dy <= rad * rad) {
				put(x, y, 40, 80, 200);
			}
		}
	}
	return img;
}

void addPath(ImDrawList* dl, const rigkit::ecs::CPath& path, ImVec2 origin, float scale,
			 ImU32 col) {
	std::vector<ImVec2> pts;
	auto flush = [&]() {
		if (pts.size() >= 2) {
			dl->AddPolyline(pts.data(), static_cast<int>(pts.size()), col, ImDrawFlags_None, 2.f);
		}
		pts.clear();
	};
	for (const auto& c : path.commands) {
		if (c.type == rigkit::ecs::CPath::Cmd::MoveTo) {
			flush();
			pts.push_back(ImVec2(origin.x + c.p.x * scale, origin.y + c.p.y * scale));
		} else if (c.type == rigkit::ecs::CPath::Cmd::LineTo ||
				   c.type == rigkit::ecs::CPath::Cmd::CubicTo ||
				   c.type == rigkit::ecs::CPath::Cmd::QuadTo ||
				   c.type == rigkit::ecs::CPath::Cmd::ArcTo) {
			pts.push_back(ImVec2(origin.x + c.p.x * scale, origin.y + c.p.y * scale));
		} else if (c.type == rigkit::ecs::CPath::Cmd::Close) {
			if (!pts.empty()) {
				pts.push_back(pts.front());
			}
			flush();
		}
	}
	flush();
}

class TraceWindow : public rigkit::ImGuiPanel {
  public:
	explicit TraceWindow(TraceApp* app)
		: ImGuiPanel("Trace", ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoDocking |
							   ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoScrollbar),
		  m_app(app) {}

	void render() override {
		if (!isVisible()) {
			return;
		}
		const ImGuiViewport* vp = ImGui::GetMainViewport();
		const ImVec2 pad = ImGui::GetStyle().DisplayWindowPadding;
		ImGui::SetNextWindowPos(ImVec2(vp->WorkPos.x + pad.x, vp->WorkPos.y + pad.y),
								ImGuiCond_FirstUseEver);
		ImGui::SetNextWindowSize(ImVec2(std::max(360.f, vp->WorkSize.x - pad.x * 2.f),
										std::max(280.f, vp->WorkSize.y - pad.y * 2.f)),
								 ImGuiCond_FirstUseEver);
		ImGuiPanel::render();
	}

  protected:
	void renderContents() override {
		if (!m_app) {
			return;
		}
		const auto& stack = m_app->stack();
		ImGui::TextDisabled("runStack  classifyShapes  red square + blue disk");
		ImGui::Spacing();
		ImGui::Text("plates %d", static_cast<int>(stack.plates.size()));
		for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
			const auto& plate = stack.plates[static_cast<size_t>(i)];
			ImGui::Text("  %s  z=%d  shapes=%d  %s",
						rigkit::trace::plateInkName(plate).c_str(), plate.z,
						static_cast<int>(plate.shapes.size()),
						plate.isField ? "field" : "marks");
			for (const auto& shape : plate.shapes) {
				ImGui::Text("    %s", rigkit::trace::shapeKindName(shape.kind));
			}
		}

		const ImVec2 origin = ImGui::GetCursorScreenPos();
		const float canvas = 280.f;
		ImGui::InvisibleButton("trace_canvas", ImVec2(canvas, canvas));
		ImDrawList* dl = ImGui::GetWindowDrawList();
		dl->AddRectFilled(origin, ImVec2(origin.x + canvas, origin.y + canvas),
						  ImGui::GetColorU32(ImGuiCol_ChildBg));
		const float scale = canvas / 96.f;
		for (const auto& plate : stack.plates) {
			if (!plate.included) {
				continue;
			}
			const ImU32 col = IM_COL32(static_cast<int>(plate.color.r * 255.f),
									   static_cast<int>(plate.color.g * 255.f),
									   static_cast<int>(plate.color.b * 255.f), 220);
			for (const auto& shape : plate.shapes) {
				addPath(dl, shape.path, origin, scale, col);
			}
		}
	}

  private:
	TraceApp* m_app = nullptr;
};

} // namespace

void TraceApp::setup() {
	spdlog::info("trace - classify a seeded raster");
	m_engine->setClearColor(0.09f, 0.10f, 0.12f, 1.0f);

	auto* packs = m_engine->getPackManager();
	if (!packs) {
		return;
	}
	packs->registerPack<rigkit::rigComponent>();
	packs->registerPack<rigkit::rigPlotFinders>();
	packs->registerPack<rigkit::rigTrace>();
	packs->registerPack<rigkit::rigImGui>();
	packs->initAll();
	packs->setupAll();

	rigkit::trace::TraceSettings settings;
	settings.inkCount = 3;
	settings.classifyShapes = true;
	settings.keepBackground = true;
	const auto src = makeScene();
	const int n = rigkit::trace::runStack(src, settings, m_stack, 0.f, 0.f, 96.f, 96.f);
	spdlog::info("trace - plates {}", n);

	if (auto* ui = m_engine->getUiManager()) {
		auto* mui = dynamic_cast<rigkit::Mui*>(ui);
		if (auto* wm = mui ? mui->getWindowManager() : nullptr) {
			wm->createWindow<TraceWindow>(this);
			wm->showWindow("Trace");
		}
	}

	if (const char* cap = std::getenv("RIGKIT_CAPTURE_PREVIEW")) {
		m_capture = (cap[0] != '\0' && cap[0] != '0');
	}
}

void TraceApp::update(float) {
	++m_frames;
	if (!m_capture || !m_engine) {
		return;
	}
	if (m_frames == 40) {
		if (auto* mui = dynamic_cast<rigkit::Mui*>(m_engine->getUiManager())) {
			mui->requestExportPng();
		}
	} else if (m_frames == 45) {
		if (GLFWwindow* win = m_engine->getWindow()) {
			glfwSetWindowShouldClose(win, GLFW_TRUE);
		}
	}
}
