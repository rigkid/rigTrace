#include "Trace.h"

#include "CPlotLayer.h"
#include "PathFitOps.h"
#include "PathFlatten.h"
#include "Potrace.h"
#include "core/util/Progress.h"
#include "ecs/MEcs.h"

#include <glm/glm.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

namespace rigkit {
namespace trace {
namespace {

constexpr float kCircleK = 0.5522847498f;

ecs::CPath roundRectPathMm(const glm::vec2& mn, const glm::vec2& mx, float r);
ecs::CPath circlePathMm(const glm::vec2& c, float r);
bool pointInRoundRect(const glm::vec2& q, const glm::vec2& mn, const glm::vec2& mx, float r);
float estimateCornerRadius(const std::vector<glm::vec2>& pts, const glm::vec2& mn,
						   const glm::vec2& mx, const std::vector<glm::vec2>* skipCorners);
void retargetCutsWithPrimitive(TraceStack& stack, int plate, int shape, float contactMm);
void completeOccupiedHoles(TraceStack& stack, bool promoteCircular);
glm::vec2 contourCentroid(const std::vector<glm::vec2>& pts);
std::vector<ecs::CPath> splitSubpaths(const ecs::CPath& path);
void appendPath(ecs::CPath& dst, const ecs::CPath& src);
struct Work;
void outlinePlatePotrace(const std::vector<uint8_t>& fg, const TraceSettings& s, const Work& work,
						 TracePlate& plate);
bool potraceFgToShape(const std::vector<uint8_t>& fg, const TraceSettings& s, const Work& work,
					  TraceShape& shape);
bool potraceExistingShape(TraceShape& shape);
bool pointInPoly(const glm::vec2& p, const std::vector<glm::vec2>& poly);
bool applyCircularStrokeMm(TraceShape& shape, const std::vector<glm::vec2>& outer,
						   const std::vector<glm::vec2>& hole);
float loopRoundness(const std::vector<glm::vec2>& pts);
bool fitCircleLoop(const std::vector<glm::vec2>& pts, glm::vec2& c, float& r);
std::vector<glm::vec2> convexHull(const std::vector<glm::vec2>& pts);
void sortRing(std::vector<glm::vec2>& pts);

bool cancelled(Progress* progress) {
	return progress && progress->cancelRequested();
}

void tickProgress(Progress* progress, const char* label, float t) {
	if (progress) {
		progress->tick(label, t);
	}
}

struct Work {
	int w = 0;
	int h = 0;
	std::vector<uint8_t> rgba;
	float drawX = 0.f;
	float drawY = 0.f;
	float drawW = 0.f;
	float drawH = 0.f;

	glm::vec2 toMm(float px, float py) const {
		const float u = (w > 1) ? (px / static_cast<float>(w - 1)) : 0.f;
		const float v = (h > 1) ? (py / static_cast<float>(h - 1)) : 0.f;
		return {drawX + u * drawW, drawY + v * drawH};
	}

	glm::vec2 toPx(float mx, float my) const {
		const float u = (drawW > 1e-6f) ? (mx - drawX) / drawW : 0.f;
		const float v = (drawH > 1e-6f) ? (my - drawY) / drawH : 0.f;
		return {u * static_cast<float>(std::max(1, w - 1)),
				v * static_cast<float>(std::max(1, h - 1))};
	}

	const uint8_t* px(int x, int y) const {
		return rgba.data() + static_cast<size_t>((y * w + x) * 4);
	}
};

void finishStrokeCenterline(TraceShape& shape, std::vector<glm::vec2> center, const Work& work,
							const TraceSettings& s, float widthPx);

Work makeWork(const rig::pixel::Raster& src, float drawX, float drawY, float drawW, float drawH,
			  int workDim, Progress* progress) {
	Work out;
	out.drawX = drawX;
	out.drawY = drawY;
	out.drawW = drawW > 0.f ? drawW : static_cast<float>(std::max(1, src.width));
	out.drawH = drawH > 0.f ? drawH : static_cast<float>(std::max(1, src.height));
	int step = 1;
	if (workDim > 0) {
		while (src.width / step > workDim || src.height / step > workDim) {
			++step;
		}
	}
	out.w = std::max(1, src.width / step);
	out.h = std::max(1, src.height / step);
	out.rgba.assign(static_cast<size_t>(out.w * out.h * 4), 255);
	const bool ok = src.width > 0 && src.height > 0 &&
					src.rgba.size() >= static_cast<size_t>(src.width * src.height * 4);
	for (int y = 0; y < out.h; ++y) {
		if ((y & 63) == 0) {
			tickProgress(progress, "Prepare",
						 0.02f + 0.08f * static_cast<float>(y) /
									 static_cast<float>(std::max(1, out.h)));
			if (cancelled(progress)) {
				out.w = 0;
				out.h = 0;
				out.rgba.clear();
				return out;
			}
		}
		for (int x = 0; x < out.w; ++x) {
			uint8_t* d = out.rgba.data() + static_cast<size_t>((y * out.w + x) * 4);
			if (!ok) {
				continue;
			}
			const int sx = std::min(src.width - 1, x * step);
			const int sy = std::min(src.height - 1, y * step);
			const uint8_t* s = src.rgba.data() + static_cast<size_t>((sy * src.width + sx) * 4);
			d[0] = s[0];
			d[1] = s[1];
			d[2] = s[2];
			d[3] = s[3];
		}
	}
	return out;
}

void boxBlur(Work& img, float radius) {
	const int r = static_cast<int>(std::lround(std::max(0.f, radius)));
	if (r <= 0 || img.w < 2 || img.h < 2) {
		return;
	}
	std::vector<uint8_t> tmp = img.rgba;
	auto sample = [&](int x, int y, int c) {
		x = std::clamp(x, 0, img.w - 1);
		y = std::clamp(y, 0, img.h - 1);
		return tmp[static_cast<size_t>((y * img.w + x) * 4 + c)];
	};
	for (int y = 0; y < img.h; ++y) {
		for (int x = 0; x < img.w; ++x) {
			int acc[4] = {};
			int n = 0;
			for (int dy = -r; dy <= r; ++dy) {
				for (int dx = -r; dx <= r; ++dx) {
					for (int c = 0; c < 4; ++c) {
						acc[c] += sample(x + dx, y + dy, c);
					}
					++n;
				}
			}
			uint8_t* d = img.rgba.data() + static_cast<size_t>((y * img.w + x) * 4);
			for (int c = 0; c < 4; ++c) {
				d[c] = static_cast<uint8_t>(acc[c] / std::max(1, n));
			}
		}
	}
}

struct Cluster {
	float r = 0.f, g = 0.f, b = 0.f;
	int n = 0;
};

void kmeansRgb(const Work& img, int k, std::vector<uint8_t>& labels,
			   std::vector<glm::vec4>& colors) {
	k = std::clamp(k, 2, 8);
	std::vector<Cluster> cents(static_cast<size_t>(k));
	int seeded = 0;
	for (int i = 0; i < img.w * img.h && seeded == 0; ++i) {
		const uint8_t* p = img.rgba.data() + static_cast<size_t>(i * 4);
		if (p[3] < 16) {
			continue;
		}
		cents[0] = {static_cast<float>(p[0]), static_cast<float>(p[1]), static_cast<float>(p[2]),
					1};
		seeded = 1;
	}
	const int step = std::max(1, (img.w * img.h) / 1200);
	while (seeded < k) {
		float bestD = -1.f;
		Cluster best{};
		for (int i = 0; i < img.w * img.h; i += step) {
			const uint8_t* p = img.rgba.data() + static_cast<size_t>(i * 4);
			if (p[3] < 16) {
				continue;
			}
			float nearest = 1e12f;
			for (int c = 0; c < seeded; ++c) {
				const float dr = static_cast<float>(p[0]) - cents[static_cast<size_t>(c)].r;
				const float dg = static_cast<float>(p[1]) - cents[static_cast<size_t>(c)].g;
				const float db = static_cast<float>(p[2]) - cents[static_cast<size_t>(c)].b;
				nearest = std::min(nearest, dr * dr + dg * dg + db * db);
			}
			if (nearest > bestD) {
				bestD = nearest;
				best = {static_cast<float>(p[0]), static_cast<float>(p[1]),
						static_cast<float>(p[2]), 1};
			}
		}
		if (bestD <= 1.f) {
			break;
		}
		cents[static_cast<size_t>(seeded++)] = best;
	}
	k = std::max(2, seeded);
	cents.resize(static_cast<size_t>(k));

	labels.assign(static_cast<size_t>(img.w * img.h), 0);
	for (int iter = 0; iter < 8; ++iter) {
		std::vector<Cluster> acc(static_cast<size_t>(k));
		for (int i = 0; i < img.w * img.h; ++i) {
			const uint8_t* p = img.rgba.data() + static_cast<size_t>(i * 4);
			int best = 0;
			float bestD = 1e12f;
			for (int c = 0; c < k; ++c) {
				const float dr = static_cast<float>(p[0]) - cents[static_cast<size_t>(c)].r;
				const float dg = static_cast<float>(p[1]) - cents[static_cast<size_t>(c)].g;
				const float db = static_cast<float>(p[2]) - cents[static_cast<size_t>(c)].b;
				const float d = dr * dr + dg * dg + db * db;
				if (d < bestD) {
					bestD = d;
					best = c;
				}
			}
			labels[static_cast<size_t>(i)] = static_cast<uint8_t>(best);
			auto& a = acc[static_cast<size_t>(best)];
			a.r += p[0];
			a.g += p[1];
			a.b += p[2];
			++a.n;
		}
		for (int c = 0; c < k; ++c) {
			if (acc[static_cast<size_t>(c)].n > 0) {
				const float n = static_cast<float>(acc[static_cast<size_t>(c)].n);
				cents[static_cast<size_t>(c)].r = acc[static_cast<size_t>(c)].r / n;
				cents[static_cast<size_t>(c)].g = acc[static_cast<size_t>(c)].g / n;
				cents[static_cast<size_t>(c)].b = acc[static_cast<size_t>(c)].b / n;
			}
		}
	}
	colors.resize(static_cast<size_t>(k));
	for (int c = 0; c < k; ++c) {
		colors[static_cast<size_t>(c)] = {cents[static_cast<size_t>(c)].r / 255.f,
										  cents[static_cast<size_t>(c)].g / 255.f,
										  cents[static_cast<size_t>(c)].b / 255.f, 1.f};
	}
}

glm::vec3 rgbToLab(float r, float g, float b) {
	auto lin = [](float c) {
		c = std::clamp(c, 0.f, 1.f);
		return c <= 0.04045f ? c / 12.92f : std::pow((c + 0.055f) / 1.055f, 2.4f);
	};
	const float R = lin(r);
	const float G = lin(g);
	const float B = lin(b);
	float x = (R * 0.4124564f + G * 0.3575761f + B * 0.1804375f) / 0.95047f;
	float y = R * 0.2126729f + G * 0.7151522f + B * 0.0721750f;
	float z = (R * 0.0193339f + G * 0.1191920f + B * 0.9503041f) / 1.08883f;
	auto f = [](float t) { return t > 0.008856f ? std::cbrt(t) : t * 7.787f + 16.f / 116.f; };
	x = f(x);
	y = f(y);
	z = f(z);
	return {116.f * y - 16.f, 500.f * (x - y), 200.f * (y - z)};
}

float floodLabTol(float satFloor) {
	return 8.f + std::clamp(satFloor, 0.f, 0.6f) * 40.f;
}

void collectLocked(const TraceStack* reserved, TraceStack& kept, std::vector<glm::vec4>& lockOff,
				   bool& haveLockedField) {
	kept.clear();
	lockOff.clear();
	haveLockedField = false;
	if (!reserved) {
		return;
	}
	for (const auto& p : reserved->plates) {
		if (!p.locked) {
			continue;
		}
		kept.plates.push_back(p);
		if (p.isField) {
			haveLockedField = true;
		}
		if (!p.included) {
			lockOff.push_back(p.color);
		}
	}
}

void reassignZ(TraceStack& st) {
	for (int z = 0; z < static_cast<int>(st.plates.size()); ++z) {
		st.plates[static_cast<size_t>(z)].z = z;
	}
}

void punchLockedOn(Work& img, const TraceStack& kept, float satFloor) {
	const float labTol2 = floodLabTol(satFloor) * floodLabTol(satFloor);
	std::vector<glm::vec3> seeds;
	for (const auto& p : kept.plates) {
		if (p.included && !p.isField) {
			seeds.push_back(rgbToLab(p.color.r, p.color.g, p.color.b));
		}
	}
	if (seeds.empty()) {
		return;
	}
	const int nPx = img.w * img.h;
	for (int i = 0; i < nPx; ++i) {
		uint8_t* p = img.rgba.data() + static_cast<size_t>(i * 4);
		if (p[3] < 16) {
			continue;
		}
		const glm::vec3 lab = rgbToLab(p[0] / 255.f, p[1] / 255.f, p[2] / 255.f);
		for (const auto& seed : seeds) {
			const glm::vec3 d = lab - seed;
			if (glm::dot(d, d) <= labTol2) {
				p[3] = 0;
				break;
			}
		}
	}
}

bool labCloseCol(const glm::vec4& a, const glm::vec4& b, float tol2) {
	const glm::vec3 d = rgbToLab(a.r, a.g, a.b) - rgbToLab(b.r, b.g, b.b);
	return glm::dot(d, d) <= tol2;
}

void mergeLockOffInks(std::vector<uint8_t>& labels, std::vector<glm::vec4>& colors,
					  const std::vector<glm::vec4>& lockOff, float satFloor) {
	const int n = static_cast<int>(colors.size());
	if (n < 2 || lockOff.empty()) {
		return;
	}
	const float mergeTol = floodLabTol(satFloor) * 1.45f;
	const float mergeTol2 = mergeTol * mergeTol;
	auto parked = [&](int i) {
		for (const auto& off : lockOff) {
			if (labCloseCol(colors[static_cast<size_t>(i)], off, mergeTol2)) {
				return true;
			}
		}
		return false;
	};
	std::vector<int> dest(static_cast<size_t>(n));
	std::iota(dest.begin(), dest.end(), 0);
	for (int i = 0; i < n; ++i) {
		if (!parked(i)) {
			continue;
		}
		const glm::vec3 ia =
			rgbToLab(colors[static_cast<size_t>(i)].r, colors[static_cast<size_t>(i)].g,
					 colors[static_cast<size_t>(i)].b);
		int best = -1;
		float bestD = 1e12f;
		auto consider = [&](int j, bool skipParked) {
			if (j == i || (skipParked && parked(j))) {
				return;
			}
			const glm::vec3 d =
				ia - rgbToLab(colors[static_cast<size_t>(j)].r, colors[static_cast<size_t>(j)].g,
							  colors[static_cast<size_t>(j)].b);
			const float d2 = glm::dot(d, d);
			if (d2 < bestD) {
				bestD = d2;
				best = j;
			}
		};
		for (int j = 0; j < n; ++j) {
			consider(j, true);
		}
		if (best < 0) {
			for (int j = 0; j < n; ++j) {
				consider(j, false);
			}
		}
		if (best >= 0) {
			dest[static_cast<size_t>(i)] = best;
		}
	}
	for (int i = 0; i < n; ++i) {
		int t = dest[static_cast<size_t>(i)];
		int guard = 0;
		while (t != dest[static_cast<size_t>(t)] && guard++ < n) {
			t = dest[static_cast<size_t>(t)];
		}
		dest[static_cast<size_t>(i)] = t;
	}
	for (uint8_t& v : labels) {
		if (v < n) {
			v = static_cast<uint8_t>(dest[static_cast<size_t>(v)]);
		}
	}
}

void maskTransparentLabels(const Work& img, std::vector<uint8_t>& labels) {
	const int nPx = img.w * img.h;
	if (static_cast<int>(labels.size()) < nPx) {
		return;
	}
	for (int i = 0; i < nPx; ++i) {
		if (img.rgba[static_cast<size_t>(i * 4 + 3)] < 16) {
			labels[static_cast<size_t>(i)] = 255;
		}
	}
}

// Magic wand: flood similar Lab, then merge regions that are the same ink.
// Tiny fringe joins the neighbour it touches most, not a distant hue.
void floodSelectInks(const Work& img, int want, float satFloor, float speckle,
					 std::vector<uint8_t>& labels, std::vector<glm::vec4>& colors) {
	want = std::clamp(want, 2, 8);
	const int nPx = img.w * img.h;
	labels.assign(static_cast<size_t>(nPx), 0);
	colors.clear();
	if (nPx < 1) {
		return;
	}

	const float labTol = floodLabTol(satFloor);
	const float labTol2 = labTol * labTol;
	const float mergeTol = labTol * 1.45f;
	const float mergeTol2 = mergeTol * mergeTol;
	const float keepApart2 = 32.f * 32.f;

	std::vector<glm::vec3> lab(static_cast<size_t>(nPx));
	for (int i = 0; i < nPx; ++i) {
		const uint8_t* p = img.rgba.data() + static_cast<size_t>(i * 4);
		lab[static_cast<size_t>(i)] = rgbToLab(p[0] / 255.f, p[1] / 255.f, p[2] / 255.f);
	}

	std::vector<int> regionOf(static_cast<size_t>(nPx), -1);
	struct Acc {
		float r = 0.f, g = 0.f, b = 0.f, L = 0.f, A = 0.f, B = 0.f;
		int n = 0;
	};
	std::vector<Acc> acc;
	std::vector<int> st;
	st.reserve(256);

	for (int i = 0; i < nPx; ++i) {
		if (regionOf[static_cast<size_t>(i)] >= 0) {
			continue;
		}
		const uint8_t* p = img.rgba.data() + static_cast<size_t>(i * 4);
		if (p[3] < 16) {
			continue;
		}
		const glm::vec3 seed = lab[static_cast<size_t>(i)];
		const int id = static_cast<int>(acc.size());
		Acc a{};
		st.clear();
		st.push_back(i);
		regionOf[static_cast<size_t>(i)] = id;
		while (!st.empty()) {
			const int cur = st.back();
			st.pop_back();
			const uint8_t* q = img.rgba.data() + static_cast<size_t>(cur * 4);
			a.r += q[0];
			a.g += q[1];
			a.b += q[2];
			a.L += lab[static_cast<size_t>(cur)].x;
			a.A += lab[static_cast<size_t>(cur)].y;
			a.B += lab[static_cast<size_t>(cur)].z;
			++a.n;
			const int x = cur % img.w;
			const int y = cur / img.w;
			const int nb[4] = {x > 0 ? cur - 1 : -1, x + 1 < img.w ? cur + 1 : -1,
							   y > 0 ? cur - img.w : -1, y + 1 < img.h ? cur + img.w : -1};
			for (int k : nb) {
				if (k < 0 || regionOf[static_cast<size_t>(k)] >= 0) {
					continue;
				}
				if (img.rgba[static_cast<size_t>(k * 4 + 3)] < 16) {
					continue;
				}
				const glm::vec3 d = lab[static_cast<size_t>(k)] - seed;
				if (glm::dot(d, d) > labTol2) {
					continue;
				}
				regionOf[static_cast<size_t>(k)] = id;
				st.push_back(k);
			}
		}
		acc.push_back(a);
	}

	const int nReg = static_cast<int>(acc.size());
	if (nReg <= 0) {
		return;
	}

	std::vector<int> parent(static_cast<size_t>(nReg));
	std::iota(parent.begin(), parent.end(), 0);
	auto find = [&](auto&& self, int i) -> int {
		if (parent[static_cast<size_t>(i)] != i) {
			parent[static_cast<size_t>(i)] = self(self, parent[static_cast<size_t>(i)]);
		}
		return parent[static_cast<size_t>(i)];
	};
	auto unite = [&](int a, int b) {
		a = find(find, a);
		b = find(find, b);
		if (a == b) {
			return;
		}
		if (acc[static_cast<size_t>(a)].n < acc[static_cast<size_t>(b)].n) {
			std::swap(a, b);
		}
		parent[static_cast<size_t>(b)] = a;
		auto& A = acc[static_cast<size_t>(a)];
		const auto& B = acc[static_cast<size_t>(b)];
		A.r += B.r;
		A.g += B.g;
		A.b += B.b;
		A.L += B.L;
		A.A += B.A;
		A.B += B.B;
		A.n += B.n;
	};
	auto meanLab = [&](int r) {
		const auto& a = acc[static_cast<size_t>(r)];
		const float inv = 1.f / static_cast<float>(std::max(1, a.n));
		return glm::vec3(a.L * inv, a.A * inv, a.B * inv);
	};

	const int tiny = std::max(8, static_cast<int>(speckle));
	for (int pass = 0; pass < 8; ++pass) {
		std::vector<std::unordered_map<int, int>> border(static_cast<size_t>(nReg));
		for (int y = 0; y < img.h; ++y) {
			for (int x = 0; x < img.w; ++x) {
				const int i = y * img.w + x;
				if (regionOf[static_cast<size_t>(i)] < 0) {
					continue;
				}
				const int a = find(find, regionOf[static_cast<size_t>(i)]);
				auto bump = [&](int k) {
					if (k < 0 || regionOf[static_cast<size_t>(k)] < 0) {
						return;
					}
					const int b = find(find, regionOf[static_cast<size_t>(k)]);
					if (a != b) {
						++border[static_cast<size_t>(a)][b];
					}
				};
				if (x + 1 < img.w) {
					bump(i + 1);
				}
				if (y + 1 < img.h) {
					bump(i + img.w);
				}
			}
		}
		bool did = false;
		for (int r = 0; r < nReg; ++r) {
			if (find(find, r) != r || acc[static_cast<size_t>(r)].n >= tiny) {
				continue;
			}
			int best = -1;
			int bestN = 0;
			for (const auto& [nb, c] : border[static_cast<size_t>(r)]) {
				const int b = find(find, nb);
				if (b != r && c > bestN) {
					bestN = c;
					best = b;
				}
			}
			if (best >= 0) {
				unite(r, best);
				did = true;
			}
		}
		if (!did) {
			break;
		}
	}

	auto closestPair = [&](float maxD2, int& outA, int& outB, float& outD2) {
		outA = -1;
		outB = -1;
		outD2 = maxD2;
		for (int i = 0; i < nReg; ++i) {
			if (find(find, i) != i) {
				continue;
			}
			const glm::vec3 ia = meanLab(i);
			for (int j = i + 1; j < nReg; ++j) {
				if (find(find, j) != j) {
					continue;
				}
				const glm::vec3 d = ia - meanLab(j);
				const float d2 = glm::dot(d, d);
				if (d2 < outD2) {
					outD2 = d2;
					outA = i;
					outB = j;
				}
			}
		}
	};

	for (;;) {
		int a = -1;
		int b = -1;
		float d2 = 0.f;
		closestPair(mergeTol2, a, b, d2);
		if (a < 0) {
			break;
		}
		unite(a, b);
	}

	int roots = 0;
	for (int r = 0; r < nReg; ++r) {
		if (find(find, r) == r) {
			++roots;
		}
	}
	while (roots > want) {
		int a = -1;
		int b = -1;
		float d2 = 0.f;
		closestPair(keepApart2, a, b, d2);
		if (a < 0) {
			break;
		}
		unite(a, b);
		--roots;
	}

	std::vector<int> remap(static_cast<size_t>(nReg), -1);
	int nInk = 0;
	for (int r = 0; r < nReg; ++r) {
		if (find(find, r) != r) {
			continue;
		}
		if (nInk >= 255) {
			break;
		}
		remap[static_cast<size_t>(r)] = nInk++;
		const auto& a = acc[static_cast<size_t>(r)];
		const float inv = 1.f / static_cast<float>(std::max(1, a.n)) / 255.f;
		colors.push_back({a.r * inv, a.g * inv, a.b * inv, 1.f});
	}
	if (nInk <= 0) {
		colors.push_back({0.f, 0.f, 0.f, 1.f});
		nInk = 1;
	}
	for (int i = 0; i < nPx; ++i) {
		if (regionOf[static_cast<size_t>(i)] < 0) {
			labels[static_cast<size_t>(i)] = 0;
			continue;
		}
		const int root = find(find, regionOf[static_cast<size_t>(i)]);
		const int ink = remap[static_cast<size_t>(root)];
		labels[static_cast<size_t>(i)] = static_cast<uint8_t>(ink >= 0 ? ink : 0);
	}
}

void speckleClean(std::vector<uint8_t>& labels, int w, int h) {
	// Only flip true speckles. 3x3 majority ate 1-2px strokes and small dots.
	std::vector<uint8_t> src = labels;
	for (int y = 1; y < h - 1; ++y) {
		for (int x = 1; x < w - 1; ++x) {
			const int self = src[static_cast<size_t>(y * w + x)];
			int same = 0;
			int hist[16] = {};
			int best = self;
			int bestN = 0;
			for (int dy = -1; dy <= 1; ++dy) {
				for (int dx = -1; dx <= 1; ++dx) {
					if (dx == 0 && dy == 0) {
						continue;
					}
					const int lab = src[static_cast<size_t>((y + dy) * w + (x + dx))];
					if (lab == self) {
						++same;
					}
					if (lab >= 0 && lab < 16) {
						++hist[lab];
						if (hist[lab] > bestN) {
							bestN = hist[lab];
							best = lab;
						}
					}
				}
			}
			if (same <= 1 && bestN >= 3 && best != self) {
				labels[static_cast<size_t>(y * w + x)] = static_cast<uint8_t>(best);
			}
		}
	}
}

struct IPt {
	int x = 0;
	int y = 0;
	bool operator==(const IPt& o) const { return x == o.x && y == o.y; }
};

struct IPtHash {
	size_t operator()(const IPt& p) const {
		return (static_cast<size_t>(p.x) * 73856093u) ^ (static_cast<size_t>(p.y) * 19349663u);
	}
};

std::vector<std::vector<glm::vec2>> marchingLoops(const std::vector<uint8_t>& fg, int w, int h) {
	std::unordered_map<IPt, IPt, IPtHash> next;
	auto isFg = [&](int x, int y) {
		return x >= 0 && y >= 0 && x < w && y < h && fg[static_cast<size_t>(y * w + x)] != 0;
	};
	for (int y = -1; y < h; ++y) {
		for (int x = -1; x < w; ++x) {
			const int bits = (isFg(x, y) ? 1 : 0) | (isFg(x + 1, y) ? 2 : 0) |
							 (isFg(x + 1, y + 1) ? 4 : 0) | (isFg(x, y + 1) ? 8 : 0);
			if (bits == 0 || bits == 15) {
				continue;
			}
			const IPt n{2 * x + 1, 2 * y};
			const IPt e{2 * x + 2, 2 * y + 1};
			const IPt s{2 * x + 1, 2 * y + 2};
			const IPt west{2 * x, 2 * y + 1};
			IPt a{}, b{};
			bool two = false;
			IPt a2{}, b2{};
			switch (bits) {
			case 1:
				a = west;
				b = n;
				break;
			case 2:
				a = n;
				b = e;
				break;
			case 3:
				a = west;
				b = e;
				break;
			case 4:
				a = e;
				b = s;
				break;
			case 5:
				a = west;
				b = n;
				two = true;
				a2 = e;
				b2 = s;
				break;
			case 6:
				a = n;
				b = s;
				break;
			case 7:
				a = west;
				b = s;
				break;
			case 8:
				a = s;
				b = west;
				break;
			case 9:
				a = s;
				b = n;
				break;
			case 10:
				a = n;
				b = e;
				two = true;
				a2 = s;
				b2 = west;
				break;
			case 11:
				a = s;
				b = e;
				break;
			case 12:
				a = e;
				b = west;
				break;
			case 13:
				a = e;
				b = n;
				break;
			case 14:
				a = n;
				b = west;
				break;
			default:
				continue;
			}
			next[a] = b;
			if (two) {
				next[a2] = b2;
			}
		}
	}

	std::vector<std::vector<glm::vec2>> loops;
	while (!next.empty()) {
		auto it = next.begin();
		const IPt start = it->first;
		std::vector<glm::vec2> loop;
		IPt cur = start;
		for (int guard = 0; guard < w * h * 4 && !next.empty(); ++guard) {
			auto f = next.find(cur);
			if (f == next.end()) {
				break;
			}
			loop.push_back({cur.x * 0.5f, cur.y * 0.5f});
			const IPt nxt = f->second;
			next.erase(f);
			cur = nxt;
			if (cur == start) {
				loop.push_back({start.x * 0.5f, start.y * 0.5f});
				break;
			}
		}
		if (loop.size() >= 4) {
			loops.push_back(std::move(loop));
		}
	}
	return loops;
}

float shoelace(const std::vector<glm::vec2>& pts) {
	if (pts.size() < 3) {
		return 0.f;
	}
	double acc = 0.0;
	for (size_t i = 0; i + 1 < pts.size(); ++i) {
		acc += static_cast<double>(pts[i].x) * pts[i + 1].y -
			   static_cast<double>(pts[i + 1].x) * pts[i].y;
	}
	return static_cast<float>(std::abs(acc) * 0.5);
}

float perimeter(const std::vector<glm::vec2>& pts) {
	float len = 0.f;
	for (size_t i = 1; i < pts.size(); ++i) {
		len += glm::length(pts[i] - pts[i - 1]);
	}
	return len;
}

void simplify(std::vector<glm::vec2>& pts, float tol) {
	if (pts.size() < 3 || tol <= 0.f) {
		return;
	}
	std::vector<uint8_t> keep(pts.size(), 0);
	keep.front() = 1;
	keep.back() = 1;
	std::vector<std::pair<size_t, size_t>> stack;
	stack.emplace_back(0, pts.size() - 1);
	while (!stack.empty()) {
		const auto [i0, i1] = stack.back();
		stack.pop_back();
		float maxD = 0.f;
		size_t mid = i0;
		const glm::vec2 a = pts[i0];
		const glm::vec2 b = pts[i1];
		const glm::vec2 ab = b - a;
		const float ab2 = glm::dot(ab, ab);
		for (size_t i = i0 + 1; i < i1; ++i) {
			float d = 0.f;
			if (ab2 < 1e-12f) {
				d = glm::length(pts[i] - a);
			} else {
				const float t = std::clamp(glm::dot(pts[i] - a, ab) / ab2, 0.f, 1.f);
				d = glm::length(pts[i] - (a + ab * t));
			}
			if (d > maxD) {
				maxD = d;
				mid = i;
			}
		}
		if (maxD > tol) {
			keep[mid] = 1;
			stack.emplace_back(i0, mid);
			stack.emplace_back(mid, i1);
		}
	}
	std::vector<glm::vec2> out;
	for (size_t i = 0; i < pts.size(); ++i) {
		if (keep[i]) {
			out.push_back(pts[i]);
		}
	}
	pts.swap(out);
}

ecs::CPath polyPath(const std::vector<glm::vec2>& mm) {
	ecs::CPath path;
	if (mm.size() < 3) {
		return path;
	}
	using Cmd = ecs::CPath::Cmd;
	path.commands.push_back({Cmd::MoveTo, mm.front(), {}, {}});
	for (size_t i = 1; i < mm.size(); ++i) {
		if (glm::length(mm[i] - mm[i - 1]) < 1e-4f) {
			continue;
		}
		path.commands.push_back({Cmd::LineTo, mm[i], {}, {}});
	}
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

ecs::CPath circlePath(const glm::vec2& c, float r, const Work& work) {
	using Cmd = ecs::CPath::Cmd;
	const float k = r * kCircleK;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, work.toMm(c.x + r, c.y), {}, {}});
	path.commands.push_back({Cmd::CubicTo, work.toMm(c.x, c.y + r), work.toMm(c.x + r, c.y + k),
							 work.toMm(c.x + k, c.y + r)});
	path.commands.push_back({Cmd::CubicTo, work.toMm(c.x - r, c.y), work.toMm(c.x - k, c.y + r),
							 work.toMm(c.x - r, c.y + k)});
	path.commands.push_back({Cmd::CubicTo, work.toMm(c.x, c.y - r), work.toMm(c.x - r, c.y - k),
							 work.toMm(c.x - k, c.y - r)});
	path.commands.push_back({Cmd::CubicTo, work.toMm(c.x + r, c.y), work.toMm(c.x + k, c.y - r),
							 work.toMm(c.x + r, c.y - k)});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

void appendLoopMm(ecs::CPath& path, const std::vector<glm::vec2>& loop, const Work& work) {
	if (loop.size() < 3) {
		return;
	}
	using Cmd = ecs::CPath::Cmd;
	path.commands.push_back({Cmd::MoveTo, work.toMm(loop[0].x, loop[0].y), {}, {}});
	for (size_t i = 1; i < loop.size(); ++i) {
		if (glm::length(loop[i] - loop[i - 1]) < 1e-4f) {
			continue;
		}
		path.commands.push_back({Cmd::LineTo, work.toMm(loop[i].x, loop[i].y), {}, {}});
	}
	path.commands.push_back({Cmd::Close, {}, {}, {}});
}

bool loopInside(const std::vector<glm::vec2>& inner, const std::vector<glm::vec2>& outer) {
	if (inner.empty() || outer.size() < 3) {
		return false;
	}
	const glm::vec2 p = inner[inner.size() / 2];
	bool hit = false;
	for (size_t i = 0, j = outer.size() - 1; i < outer.size(); j = i++) {
		const glm::vec2& a = outer[j];
		const glm::vec2& b = outer[i];
		if (((a.y > p.y) != (b.y > p.y)) &&
			(p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y + 1e-8f) + a.x)) {
			hit = !hit;
		}
	}
	return hit;
}

bool minObb(const std::vector<glm::vec2>& loop, float& ang, glm::vec2& mn, glm::vec2& mx) {
	if (loop.size() < 4) {
		return false;
	}
	float best = 1e12f;
	ang = 0.f;
	mn = {0.f, 0.f};
	mx = {0.f, 0.f};
	for (int a = 0; a < 90; a += 2) {
		const float rad = glm::radians(static_cast<float>(a));
		const float cs = std::cos(rad);
		const float sn = std::sin(rad);
		glm::vec2 tmn{1e12f, 1e12f};
		glm::vec2 tmx{-1e12f, -1e12f};
		for (const auto& p : loop) {
			const glm::vec2 q{p.x * cs + p.y * sn, -p.x * sn + p.y * cs};
			tmn = glm::min(tmn, q);
			tmx = glm::max(tmx, q);
		}
		const float area = (tmx.x - tmn.x) * (tmx.y - tmn.y);
		if (area > 0.f && area < best) {
			best = area;
			ang = rad;
			mn = tmn;
			mx = tmx;
		}
	}
	return best < 1e12f;
}

ecs::CPath stadiumPath(const glm::vec2& c, float halfAlong, float r, float ang, const Work& work) {
	const float cs = std::cos(ang);
	const float sn = std::sin(ang);
	auto rot = [&](float x, float y) {
		return work.toMm(c.x + x * cs - y * sn, c.y + x * sn + y * cs);
	};
	const float k = r * kCircleK;
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, rot(halfAlong, -r), {}, {}});
	path.commands.push_back({Cmd::LineTo, rot(-halfAlong, -r), {}, {}});
	path.commands.push_back({Cmd::CubicTo, rot(-halfAlong - r, 0.f), rot(-halfAlong, -r - k),
							 rot(-halfAlong - r - k, 0.f)});
	path.commands.push_back(
		{Cmd::CubicTo, rot(-halfAlong, r), rot(-halfAlong - r, k), rot(-halfAlong, r + k)});
	path.commands.push_back({Cmd::LineTo, rot(halfAlong, r), {}, {}});
	path.commands.push_back({Cmd::CubicTo, rot(halfAlong + r, 0.f), rot(halfAlong, r + k),
							 rot(halfAlong + r + k, 0.f)});
	path.commands.push_back(
		{Cmd::CubicTo, rot(halfAlong, -r), rot(halfAlong + r, -k), rot(halfAlong, -r - k)});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

int findField(const std::vector<uint8_t>& labels, int w, int h, int nLab) {
	std::vector<int> touch(static_cast<size_t>(nLab), 0);
	std::vector<int> area(static_cast<size_t>(nLab), 0);
	auto bump = [&](size_t i) {
		const int lab = labels[i];
		if (lab >= 0 && lab < nLab) {
			++touch[static_cast<size_t>(lab)];
		}
	};
	for (int x = 0; x < w; ++x) {
		bump(static_cast<size_t>(x));
		bump(static_cast<size_t>((h - 1) * w + x));
	}
	for (int y = 0; y < h; ++y) {
		bump(static_cast<size_t>(y * w));
		bump(static_cast<size_t>(y * w + (w - 1)));
	}
	for (uint8_t v : labels) {
		if (v < nLab) {
			++area[v];
		}
	}
	// Field = ink that owns the frame. Area used to beat edge (a large hill
	// stole the page fill and painted the preview white).
	int best = 0;
	int bestTouch = -1;
	int bestArea = -1;
	for (int i = 0; i < nLab; ++i) {
		const int t = touch[static_cast<size_t>(i)];
		const int a = area[static_cast<size_t>(i)];
		if (t > bestTouch || (t == bestTouch && a > bestArea)) {
			bestTouch = t;
			bestArea = a;
			best = i;
		}
	}
	return best;
}

bool hatchy(const std::vector<uint8_t>& raw, int w, int h, int lab) {
	int flips = 0;
	int n = 0;
	for (int y = 1; y < h; ++y) {
		for (int x = 1; x < w; ++x) {
			const uint8_t v = raw[static_cast<size_t>(y * w + x)];
			if (v != static_cast<uint8_t>(lab)) {
				continue;
			}
			++n;
			if (raw[static_cast<size_t>(y * w + x - 1)] != v) {
				++flips;
			}
			if (raw[static_cast<size_t>((y - 1) * w + x)] != v) {
				++flips;
			}
		}
	}
	if (n <= 200 || static_cast<float>(flips) / static_cast<float>(n) <= 0.18f) {
		return false;
	}
	// Several small islands (dots) also have a high edge ratio. Hatch is one mass.
	std::vector<uint8_t> seen(static_cast<size_t>(w * h), 0);
	int ccs = 0;
	int minx = w;
	int miny = h;
	int maxx = -1;
	int maxy = -1;
	std::vector<int> st;
	for (int i = 0; i < w * h; ++i) {
		if (raw[static_cast<size_t>(i)] != static_cast<uint8_t>(lab) ||
			seen[static_cast<size_t>(i)]) {
			continue;
		}
		++ccs;
		if (ccs > 2) {
			return false;
		}
		st.clear();
		st.push_back(i);
		seen[static_cast<size_t>(i)] = 1;
		while (!st.empty()) {
			const int cur = st.back();
			st.pop_back();
			const int x = cur % w;
			const int y = cur / w;
			minx = std::min(minx, x);
			miny = std::min(miny, y);
			maxx = std::max(maxx, x);
			maxy = std::max(maxy, y);
			const int nb[4] = {x > 0 ? cur - 1 : -1, x + 1 < w ? cur + 1 : -1, y > 0 ? cur - w : -1,
							   y + 1 < h ? cur + w : -1};
			for (int k : nb) {
				if (k < 0 || seen[static_cast<size_t>(k)] ||
					raw[static_cast<size_t>(k)] != static_cast<uint8_t>(lab)) {
					continue;
				}
				seen[static_cast<size_t>(k)] = 1;
				st.push_back(k);
			}
		}
	}
	// One mass whose bbox centre is empty is a ring / C, not hatch.
	if (ccs == 1 && minx <= maxx) {
		const int cx = (minx + maxx) / 2;
		const int cy = (miny + maxy) / 2;
		if (raw[static_cast<size_t>(cy * w + cx)] != static_cast<uint8_t>(lab)) {
			return false;
		}
	}
	return true;
}

void dilate(std::vector<uint8_t>& fg, int w, int h, int times) {
	for (int t = 0; t < times; ++t) {
		std::vector<uint8_t> src = fg;
		for (int y = 0; y < h; ++y) {
			for (int x = 0; x < w; ++x) {
				if (src[static_cast<size_t>(y * w + x)] != 0) {
					continue;
				}
				bool grow = false;
				for (int dy = -1; dy <= 1 && !grow; ++dy) {
					for (int dx = -1; dx <= 1 && !grow; ++dx) {
						const int nx = x + dx;
						const int ny = y + dy;
						if (nx >= 0 && ny >= 0 && nx < w && ny < h &&
							src[static_cast<size_t>(ny * w + nx)] != 0) {
							grow = true;
						}
					}
				}
				if (grow) {
					fg[static_cast<size_t>(y * w + x)] = 1;
				}
			}
		}
	}
}

void erode(std::vector<uint8_t>& fg, int w, int h, int times) {
	for (int t = 0; t < times; ++t) {
		std::vector<uint8_t> src = fg;
		for (int y = 0; y < h; ++y) {
			for (int x = 0; x < w; ++x) {
				if (src[static_cast<size_t>(y * w + x)] == 0) {
					continue;
				}
				bool keep = true;
				for (int dy = -1; dy <= 1 && keep; ++dy) {
					for (int dx = -1; dx <= 1 && keep; ++dx) {
						const int nx = x + dx;
						const int ny = y + dy;
						if (nx < 0 || ny < 0 || nx >= w || ny >= h ||
							src[static_cast<size_t>(ny * w + nx)] == 0) {
							keep = false;
						}
					}
				}
				if (!keep) {
					fg[static_cast<size_t>(y * w + x)] = 0;
				}
			}
		}
	}
}

bool inkParked(const TraceSettings& s, const glm::vec4& c) {
	if (s.skipInkCount <= 0) {
		return false;
	}
	const float tol = floodLabTol(s.satFloor);
	const float tol2 = tol * tol;
	const int n = std::min(8, s.skipInkCount);
	for (int i = 0; i < n; ++i) {
		if (labCloseCol(c, s.skipInk[i], tol2)) {
			return true;
		}
	}
	return false;
}

void fitMask(std::vector<uint8_t>& fg, int w, int h, int fitPx) {
	fitSelectionMask(fg, w, h, fitPx);
}

bool labelEnclosed(const std::vector<uint8_t>& labels, int w, int h, int inner, int outer) {
	int minx = w, miny = h, maxx = -1, maxy = -1;
	int ominx = w, ominy = h, omaxx = -1, omaxy = -1;
	int edge = 0;
	int border = 0;
	int touchOuter = 0;
	int touchOther = 0;
	for (int y = 0; y < h; ++y) {
		for (int x = 0; x < w; ++x) {
			const int lab = labels[static_cast<size_t>(y * w + x)];
			if (lab == outer) {
				ominx = std::min(ominx, x);
				ominy = std::min(ominy, y);
				omaxx = std::max(omaxx, x);
				omaxy = std::max(omaxy, y);
			}
			if (lab != inner) {
				continue;
			}
			minx = std::min(minx, x);
			miny = std::min(miny, y);
			maxx = std::max(maxx, x);
			maxy = std::max(maxy, y);
			if (x == 0 || y == 0 || x == w - 1 || y == h - 1) {
				++edge;
			}
			for (int dy = -1; dy <= 1; ++dy) {
				for (int dx = -1; dx <= 1; ++dx) {
					if (dx == 0 && dy == 0) {
						continue;
					}
					const int nx = x + dx;
					const int ny = y + dy;
					if (nx < 0 || ny < 0 || nx >= w || ny >= h) {
						continue;
					}
					const int nlab = labels[static_cast<size_t>(ny * w + nx)];
					if (nlab == inner) {
						continue;
					}
					++border;
					if (nlab == outer) {
						++touchOuter;
					} else {
						++touchOther;
					}
				}
			}
		}
	}
	if (maxx < minx || omaxx < ominx) {
		return false;
	}
	if (minx < ominx - 1 || miny < ominy - 1 || maxx > omaxx + 1 || maxy > omaxy + 1) {
		return false;
	}
	if (edge > 2) {
		return false;
	}
	return border > 8 && touchOuter > 3 * touchOther;
}

bool tryStroke(const std::vector<uint8_t>& fg, const std::vector<glm::vec2>& outer, int w, int h,
			   const TraceSettings& s, const Work& work, TraceShape& shape,
			   const std::vector<glm::vec2>* hole = nullptr) {
	float area = shoelace(outer);
	float peri = perimeter(outer);
	if (hole) {
		area = std::max(0.f, area - shoelace(*hole));
		peri += perimeter(*hole);
	}
	if (area < 8.f || peri < 16.f) {
		return false;
	}
	const float width = 2.f * area / peri;
	const float circ =
		(4.f * 3.14159265f * shoelace(outer)) / (perimeter(outer) * perimeter(outer) + 1e-6f);
	if (width < 2.f || width > 0.38f * static_cast<float>(std::min(w, h))) {
		return false;
	}
	if (!hole && circ > 0.55f) {
		return false;
	}
	std::vector<uint8_t> thin = fg;
	erode(thin, w, h, std::max(1, static_cast<int>(width * 0.45f)));
	auto loops = marchingLoops(thin, w, h);
	if (loops.empty()) {
		return false;
	}
	std::sort(loops.begin(), loops.end(),
			  [](const auto& a, const auto& b) { return perimeter(a) > perimeter(b); });
	auto center = loops.front();
	if (center.size() < 2) {
		return false;
	}
	// A bitten square erodes to a short blob. A U / ribbon keeps a long spine.
	if (!hole && !s.preferStroke && perimeter(center) < 5.f * width) {
		return false;
	}
	finishStrokeCenterline(shape, std::move(center), work, s, width);
	return !shape.path.empty();
}

bool classifyCircle(const std::vector<glm::vec2>& loop, const TraceSettings& s, const Work& work,
					TraceShape& shape) {
	const float area = shoelace(loop);
	const float peri = perimeter(loop);
	if (area < 4.f || peri < 8.f) {
		return false;
	}
	const float circ = (4.f * 3.14159265f * area) / (peri * peri);
	if (circ < s.circleRoundness) {
		return false;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : loop) {
		c += p;
	}
	c /= static_cast<float>(loop.size());
	float r = 0.f;
	for (const auto& p : loop) {
		r += glm::length(p - c);
	}
	r /= static_cast<float>(loop.size());
	if (r < 1.5f) {
		return false;
	}
	shape.kind = ShapeKind::Ellipse;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = r * (work.drawW / static_cast<float>(std::max(1, work.w)));
	shape.radius2 = shape.radius;
	shape.path = circlePath(c, r, work);
	return true;
}

bool classifyRect(const std::vector<glm::vec2>& loop, const TraceSettings& s, const Work& work,
				  TraceShape& shape, bool allowCapsule) {
	float ang = 0.f;
	glm::vec2 mn{}, mx{};
	if (!minObb(loop, ang, mn, mx)) {
		return false;
	}
	const float w = mx.x - mn.x;
	const float h = mx.y - mn.y;
	const float box = w * h;
	if (w < 2.f || h < 2.f || box < 1.f) {
		return false;
	}
	const float fill = shoelace(loop) / box;
	const float aspect = std::min(w, h) / std::max(w, h);
	const bool nibbleSquare = aspect >= 0.70f && fill >= 0.68f;
	if (fill < s.squareFill && !nibbleSquare && !(allowCapsule && fill >= 0.90f)) {
		return false;
	}
	const float cx = 0.5f * (mn.x + mx.x);
	const float cy = 0.5f * (mn.y + mx.y);
	float useAng = ang;
	const float deg = std::fmod(std::abs(glm::degrees(ang)), 90.f);
	if (deg < s.axisSnapDeg || deg > 90.f - s.axisSnapDeg) {
		useAng = 0.f;
	}
	if (allowCapsule && aspect < 0.5f && fill >= 0.90f && aspect < s.squareAspect) {
		const float longHalf = 0.5f * std::max(w, h);
		const float rad = 0.5f * std::min(w, h);
		const float along = std::max(0.f, longHalf - rad);
		const float axis = (w >= h) ? useAng : useAng + glm::radians(90.f);
		const float ics = std::cos(useAng);
		const float isn = std::sin(useAng);
		const glm::vec2 pix{cx * ics - cy * isn, cx * isn + cy * ics};
		shape.kind = ShapeKind::Capsule;
		shape.center = work.toMm(pix.x, pix.y);
		shape.radius = rad * (work.drawW / static_cast<float>(std::max(1, work.w)));
		shape.path = stadiumPath(pix, along, rad, axis, work);
		return true;
	}
	if (fill < s.squareFill && !nibbleSquare) {
		return false;
	}
	float rw = w;
	float rh = h;
	if (aspect >= s.squareAspect) {
		const float side = 0.5f * (w + h);
		rw = side;
		rh = side;
	}
	const float cs = std::cos(-useAng);
	const float sn = std::sin(-useAng);
	const glm::vec2 local[4] = {{-rw * 0.5f, -rh * 0.5f},
								{rw * 0.5f, -rh * 0.5f},
								{rw * 0.5f, rh * 0.5f},
								{-rw * 0.5f, rh * 0.5f}};
	std::vector<glm::vec2> mm;
	mm.reserve(4);
	for (const auto& q : local) {
		const float rx = q.x + cx;
		const float ry = q.y + cy;
		mm.push_back(work.toMm(rx * cs - ry * sn, rx * sn + ry * cs));
	}
	shape.kind = ShapeKind::Rect;
	shape.rectMin = mm[0];
	shape.rectMax = mm[2];
	shape.path = polyPath(mm);
	return true;
}

bool classifyRoundRect(const std::vector<glm::vec2>& loop, const TraceSettings& s, const Work& work,
					   TraceShape& shape) {
	if (loop.size() < 6) {
		return false;
	}
	glm::vec2 mn = loop.front();
	glm::vec2 mx = loop.front();
	for (const auto& p : loop) {
		mn = glm::min(mn, p);
		mx = glm::max(mx, p);
	}
	const float bw = mx.x - mn.x;
	const float bh = mx.y - mn.y;
	if (bw < 4.f || bh < 4.f) {
		return false;
	}
	const float box = bw * bh;
	const float fill = shoelace(loop) / box;
	if (fill < s.squareFill * 0.92f) {
		return false;
	}
	const float rPx = estimateCornerRadius(loop, mn, mx, nullptr);
	const float minSide = std::min(bw, bh);
	if (rPx < 0.08f * minSide || rPx > 0.49f * minSide) {
		return false;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	const glm::vec2 mmn = work.toMm(mn.x, mn.y);
	const glm::vec2 mmx = work.toMm(mx.x, mx.y);
	shape.kind = ShapeKind::Rect;
	shape.rectMin = glm::min(mmn, mmx);
	shape.rectMax = glm::max(mmn, mmx);
	shape.cornerRadius = rPx * scale;
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path = roundRectPathMm(shape.rectMin, shape.rectMax, shape.cornerRadius);
	return true;
}

bool spansWork(const std::vector<glm::vec2>& loop, const Work& work) {
	float minx = 1e12f, miny = 1e12f, maxx = -1e12f, maxy = -1e12f;
	for (const auto& p : loop) {
		minx = std::min(minx, p.x);
		miny = std::min(miny, p.y);
		maxx = std::max(maxx, p.x);
		maxy = std::max(maxy, p.y);
	}
	const float mx = 0.08f * static_cast<float>(std::max(1, work.w));
	const float my = 0.08f * static_cast<float>(std::max(1, work.h));
	return minx <= mx && miny <= my && maxx >= static_cast<float>(work.w) - mx &&
		   maxy >= static_cast<float>(work.h) - my;
}

std::vector<glm::vec2> loopToMm(const std::vector<glm::vec2>& loop, const Work& work) {
	std::vector<glm::vec2> mm;
	mm.reserve(loop.size());
	for (const auto& p : loop) {
		mm.push_back(work.toMm(p.x, p.y));
	}
	return mm;
}

ecs::CPath linePathMm(const glm::vec2& a, const glm::vec2& b) {
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, a, {}, {}});
	path.commands.push_back({Cmd::LineTo, b, {}, {}});
	return path;
}

ecs::CPath ellipsePathMm(const glm::vec2& c, float rx, float ry) {
	using Cmd = ecs::CPath::Cmd;
	const float kx = rx * kCircleK;
	const float ky = ry * kCircleK;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, {c.x + rx, c.y}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {c.x, c.y + ry}, {c.x + rx, c.y + ky}, {c.x + kx, c.y + ry}});
	path.commands.push_back(
		{Cmd::CubicTo, {c.x - rx, c.y}, {c.x - kx, c.y + ry}, {c.x - rx, c.y + ky}});
	path.commands.push_back(
		{Cmd::CubicTo, {c.x, c.y - ry}, {c.x - rx, c.y - ky}, {c.x - kx, c.y - ry}});
	path.commands.push_back(
		{Cmd::CubicTo, {c.x + rx, c.y}, {c.x + kx, c.y - ry}, {c.x + rx, c.y - ky}});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

ecs::CPath regularPolyPathMm(const glm::vec2& c, float r, int sides, float rotDeg) {
	sides = std::max(3, sides);
	const float rot = glm::radians(rotDeg);
	std::vector<glm::vec2> pts;
	pts.reserve(static_cast<size_t>(sides));
	for (int i = 0; i < sides; ++i) {
		const float a = rot + static_cast<float>(i) * 6.2831853f / static_cast<float>(sides);
		pts.push_back({c.x + r * std::cos(a), c.y + r * std::sin(a)});
	}
	return polyPath(pts);
}

ecs::CPath starPathMm(const glm::vec2& c, float outer, float inner, int points, float rotDeg) {
	points = std::max(3, points);
	const float rot = glm::radians(rotDeg);
	std::vector<glm::vec2> pts;
	pts.reserve(static_cast<size_t>(points * 2));
	for (int i = 0; i < points; ++i) {
		const float a0 = rot + static_cast<float>(i) * 6.2831853f / static_cast<float>(points);
		const float a1 = a0 + 3.14159265f / static_cast<float>(points);
		pts.push_back({c.x + outer * std::cos(a0), c.y + outer * std::sin(a0)});
		pts.push_back({c.x + inner * std::cos(a1), c.y + inner * std::sin(a1)});
	}
	return polyPath(pts);
}

ecs::CPath ringPathMm(const glm::vec2& c, float outer, float inner) {
	ecs::CPath path = ellipsePathMm(c, outer, outer);
	const ecs::CPath hole = ellipsePathMm(c, inner, inner);
	path.commands.insert(path.commands.end(), hole.commands.begin(), hole.commands.end());
	return path;
}

ecs::CPath arcPathMm(const glm::vec2& c, float rx, float ry, float startDeg, float endDeg,
					 bool pie) {
	float sweep = endDeg - startDeg;
	while (sweep <= 0.f) {
		sweep += 360.f;
	}
	if (sweep > 359.f) {
		return ellipsePathMm(c, rx, ry);
	}
	const int segs = std::max(1, static_cast<int>(std::ceil(sweep / 90.f)));
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	auto pt = [&](float deg) {
		const float a = glm::radians(deg);
		return glm::vec2{c.x + rx * std::cos(a), c.y + ry * std::sin(a)};
	};
	path.commands.push_back({Cmd::MoveTo, pt(startDeg), {}, {}});
	for (int i = 0; i < segs; ++i) {
		const float a0 = startDeg + sweep * static_cast<float>(i) / static_cast<float>(segs);
		const float a1 = startDeg + sweep * static_cast<float>(i + 1) / static_cast<float>(segs);
		const float mid = 0.5f * (a0 + a1);
		const glm::vec2 p1 = pt(a1);
		const float step = glm::radians(a1 - a0);
		const float k = (4.f / 3.f) * std::tan(step * 0.25f);
		const glm::vec2 t0{-rx * std::sin(glm::radians(a0)), ry * std::cos(glm::radians(a0))};
		const glm::vec2 t1{-rx * std::sin(glm::radians(a1)), ry * std::cos(glm::radians(a1))};
		(void)mid;
		path.commands.push_back({Cmd::CubicTo, p1, pt(a0) + t0 * k, p1 - t1 * k});
	}
	if (pie) {
		path.commands.push_back({Cmd::LineTo, c, {}, {}});
	}
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

ecs::CPath offsetBandPath(const ecs::CPath& center, float halfW) {
	const auto pts = path::flattenPath(center, 0.35f);
	if (pts.size() < 2 || halfW < 1e-3f) {
		return {};
	}
	std::vector<glm::vec2> left;
	std::vector<glm::vec2> right;
	left.reserve(pts.size());
	right.reserve(pts.size());
	for (size_t i = 0; i < pts.size(); ++i) {
		glm::vec2 tang{0.f, 0.f};
		if (i + 1 < pts.size()) {
			tang += pts[i + 1] - pts[i];
		}
		if (i > 0) {
			tang += pts[i] - pts[i - 1];
		}
		if (glm::dot(tang, tang) < 1e-8f) {
			tang = {1.f, 0.f};
		}
		tang = glm::normalize(tang);
		const glm::vec2 n{-tang.y, tang.x};
		left.push_back(pts[i] + n * halfW);
		right.push_back(pts[i] - n * halfW);
	}
	std::vector<glm::vec2> band = left;
	for (auto it = right.rbegin(); it != right.rend(); ++it) {
		band.push_back(*it);
	}
	return polyPath(band);
}

bool polylineStraight(const std::vector<glm::vec2>& pts, float tol) {
	if (pts.size() < 2) {
		return false;
	}
	const glm::vec2 a = pts.front();
	const glm::vec2 b = pts.back();
	const glm::vec2 ab = b - a;
	const float ab2 = glm::dot(ab, ab) + 1e-8f;
	for (const auto& p : pts) {
		const float t = std::clamp(glm::dot(p - a, ab) / ab2, 0.f, 1.f);
		if (glm::length(p - (a + ab * t)) > tol) {
			return false;
		}
	}
	return true;
}

void finishStrokeCenterline(TraceShape& shape, std::vector<glm::vec2> center, const Work& work,
							const TraceSettings& s, float widthPx) {
	simplify(center, std::max(0.8f, s.simplifyTolerance));
	if (center.size() < 2) {
		return;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.stroked = 1;
	shape.evenOdd = 0;
	shape.strokeWidth = widthPx * scale;
	if (polylineStraight(center, std::max(1.2f, s.simplifyTolerance))) {
		shape.kind = ShapeKind::Line;
		shape.rectMin = work.toMm(center.front().x, center.front().y);
		shape.rectMax = work.toMm(center.back().x, center.back().y);
		shape.center = 0.5f * (shape.rectMin + shape.rectMax);
		shape.path = linePathMm(shape.rectMin, shape.rectMax);
		return;
	}
	shape.kind = ShapeKind::Stroke;
	const bool closed = glm::length(center.front() - center.back()) < 2.5f;
	if (closed && center.size() >= 3) {
		std::vector<std::vector<glm::vec2>> rings;
		rings.push_back(loopToMm(center, work));
		shape.path = pathEdit::fitRingsToPath(rings, std::max(0.35f, s.fitError));
		if (!shape.path.empty()) {
			return;
		}
	}
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, work.toMm(center[0].x, center[0].y), {}, {}});
	for (size_t i = 1; i < center.size(); ++i) {
		path.commands.push_back({Cmd::LineTo, work.toMm(center[i].x, center[i].y), {}, {}});
	}
	shape.path = std::move(path);
}

bool classifyLine(const std::vector<glm::vec2>& loop, const TraceSettings& s, const Work& work,
				  TraceShape& shape) {
	if (loop.size() < 4 || spansWork(loop, work)) {
		return false;
	}
	if (loopRoundness(loop) >= 0.86f) {
		return false;
	}
	float ang = 0.f;
	glm::vec2 mn{};
	glm::vec2 mx{};
	if (!minObb(loop, ang, mn, mx)) {
		return false;
	}
	const float w = mx.x - mn.x;
	const float h = mx.y - mn.y;
	const float box = w * h;
	if (w < 2.f || h < 2.f || box < 1.f) {
		return false;
	}
	if (shoelace(loop) / box < s.squareFill) {
		return false;
	}
	float useAng = ang;
	const float deg = std::fmod(std::abs(glm::degrees(ang)), 90.f);
	if (deg < s.axisSnapDeg || deg > 90.f - s.axisSnapDeg) {
		useAng = 0.f;
	}
	const float longW = std::max(w, h);
	const float shortW = std::min(w, h);
	const float axis = (w >= h) ? useAng : useAng + glm::radians(90.f);
	const float cx = 0.5f * (mn.x + mx.x);
	const float cy = 0.5f * (mn.y + mx.y);
	const float ics = std::cos(useAng);
	const float isn = std::sin(useAng);
	const glm::vec2 pix{cx * ics - cy * isn, cx * isn + cy * ics};
	const float half = 0.5f * longW;
	const glm::vec2 dir{std::cos(axis), std::sin(axis)};
	const glm::vec2 a = pix - dir * half;
	const glm::vec2 b = pix + dir * half;
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Line;
	shape.stroked = 1;
	shape.evenOdd = 0;
	shape.strokeWidth = shortW * scale;
	shape.rectMin = work.toMm(a.x, a.y);
	shape.rectMax = work.toMm(b.x, b.y);
	shape.center = 0.5f * (shape.rectMin + shape.rectMax);
	shape.rotation = glm::degrees(axis);
	shape.path = linePathMm(shape.rectMin, shape.rectMax);
	return true;
}

bool classifyEllipse(const std::vector<glm::vec2>& loop, const TraceSettings& s, const Work& work,
					 TraceShape& shape) {
	if (loop.size() < 6 || spansWork(loop, work)) {
		return false;
	}
	float ang = 0.f;
	glm::vec2 mn{};
	glm::vec2 mx{};
	if (!minObb(loop, ang, mn, mx)) {
		return false;
	}
	const float w = mx.x - mn.x;
	const float h = mx.y - mn.y;
	if (w < 4.f || h < 4.f) {
		return false;
	}
	const float rx = 0.5f * w;
	const float ry = 0.5f * h;
	const float aspect = std::min(rx, ry) / std::max(rx, ry);
	const float circ = loopRoundness(loop);
	if (aspect > 0.88f) {
		return classifyCircle(loop, s, work, shape);
	}
	if (circ < 0.55f) {
		return false;
	}
	const float fill = shoelace(loop) / (w * h);
	if (fill < 0.68f || fill > 0.90f) {
		return false;
	}
	{
		const auto hull = convexHull(loop);
		float maxE = 0.f;
		for (size_t i = 0; i < hull.size(); ++i) {
			maxE = std::max(maxE, glm::length(hull[(i + 1) % hull.size()] - hull[i]));
		}
		if (maxE > 0.55f * std::max(w, h)) {
			return false;
		}
	}
	const float cx = 0.5f * (mn.x + mx.x);
	const float cy = 0.5f * (mn.y + mx.y);
	const float ics = std::cos(ang);
	const float isn = std::sin(ang);
	const glm::vec2 pix{cx * ics - cy * isn, cx * isn + cy * ics};
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Ellipse;
	shape.center = work.toMm(pix.x, pix.y);
	shape.radius = rx * scale;
	shape.radius2 = ry * scale;
	shape.rotation = glm::degrees(ang);
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path = ellipsePathMm(shape.center, shape.radius, shape.radius2);
	return true;
}

bool circleThrough3(const glm::vec2& a, const glm::vec2& b, const glm::vec2& d, glm::vec2& c,
					float& r) {
	const float det = 2.f * (a.x * (b.y - d.y) + b.x * (d.y - a.y) + d.x * (a.y - b.y));
	if (std::abs(det) < 1e-3f) {
		return false;
	}
	const float a2 = a.x * a.x + a.y * a.y;
	const float b2 = b.x * b.x + b.y * b.y;
	const float d2 = d.x * d.x + d.y * d.y;
	c.x = (a2 * (b.y - d.y) + b2 * (d.y - a.y) + d2 * (a.y - b.y)) / det;
	c.y = (a2 * (d.x - b.x) + b2 * (a.x - d.x) + d2 * (b.x - a.x)) / det;
	r = glm::length(c - a);
	return r > 1.5f;
}

float distToSeg(const glm::vec2& p, const glm::vec2& a, const glm::vec2& b) {
	const glm::vec2 ab = b - a;
	const float ab2 = glm::dot(ab, ab) + 1e-8f;
	const float t = std::clamp(glm::dot(p - a, ab) / ab2, 0.f, 1.f);
	return glm::length(p - (a + ab * t));
}

bool classifyArc(const std::vector<glm::vec2>& loop, const TraceSettings& s, const Work& work,
				 TraceShape& shape) {
	if (loop.size() < 6 || spansWork(loop, work)) {
		return false;
	}
	std::vector<glm::vec2> hull = convexHull(loop);
	if (hull.size() < 4) {
		return false;
	}
	sortRing(hull);
	const int n = static_cast<int>(hull.size());
	int li = 0;
	float llen = 0.f;
	for (int i = 0; i < n; ++i) {
		const float e =
			glm::length(hull[static_cast<size_t>((i + 1) % n)] - hull[static_cast<size_t>(i)]);
		if (e > llen) {
			llen = e;
			li = i;
		}
	}
	const glm::vec2 a = hull[static_cast<size_t>(li)];
	const glm::vec2 b = hull[static_cast<size_t>((li + 1) % n)];
	if (llen < 4.f) {
		return false;
	}
	glm::vec2 far = a;
	float farD = 0.f;
	for (int i = 0; i < n; ++i) {
		if (i == li || i == (li + 1) % n) {
			continue;
		}
		const float d = distToSeg(hull[static_cast<size_t>(i)], a, b);
		if (d > farD) {
			farD = d;
			far = hull[static_cast<size_t>(i)];
		}
	}
	if (farD < 2.5f) {
		return false;
	}
	glm::vec2 c;
	float r = 0.f;
	if (!circleThrough3(a, b, far, c, r)) {
		return false;
	}
	int onCircle = 0;
	int onChord = 0;
	int bad = 0;
	const float circTol = std::max(1.8f, 0.14f * r);
	const float chordTol = std::max(1.8f, 0.10f * r);
	for (const auto& p : loop) {
		const float dc = std::abs(glm::length(p - c) - r);
		const float ds = distToSeg(p, a, b);
		if (ds < chordTol && ds <= dc) {
			++onChord;
		} else if (dc < circTol) {
			++onCircle;
		} else {
			++bad;
		}
	}
	if (onCircle < static_cast<int>(loop.size()) / 3) {
		return false;
	}
	if (bad > static_cast<int>(loop.size()) / 5) {
		return false;
	}
	const float angA = std::atan2(a.y - c.y, a.x - c.x);
	const float angB = std::atan2(b.y - c.y, b.x - c.x);
	const float angF = std::atan2(far.y - c.y, far.x - c.x);
	auto sweepContains = [](float start, float sweep, float q) {
		float t = q - start;
		while (t < 0.f) {
			t += 6.2831853f;
		}
		while (t >= 6.2831853f) {
			t -= 6.2831853f;
		}
		return t <= sweep + 0.02f;
	};
	float start = angA;
	float sweep = angB - angA;
	while (sweep < 0.f) {
		sweep += 6.2831853f;
	}
	if (!sweepContains(start, sweep, angF)) {
		start = angB;
		sweep = 6.2831853f - sweep;
	}
	const float spanDeg = glm::degrees(sweep);
	if (spanDeg < 80.f || spanDeg > 270.f) {
		return false;
	}
	const bool pie = onChord > static_cast<int>(loop.size()) / 12;
	(void)s;
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Arc;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = r * scale;
	shape.radius2 = shape.radius;
	shape.startDeg = glm::degrees(start);
	shape.endDeg = shape.startDeg + spanDeg;
	shape.pie = pie ? 1 : 0;
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path =
		arcPathMm(shape.center, shape.radius, shape.radius2, shape.startDeg, shape.endDeg, pie);
	return true;
}

bool classifyRing(const std::vector<glm::vec2>& outer, const std::vector<glm::vec2>& hole,
				  const Work& work, TraceShape& shape) {
	glm::vec2 c;
	glm::vec2 ch;
	float R = 0.f;
	float r = 0.f;
	if (!fitCircleLoop(outer, c, R) || !fitCircleLoop(hole, ch, r) || R <= r) {
		return false;
	}
	if (glm::length(c - ch) > 0.22f * R) {
		return false;
	}
	if (loopRoundness(outer) < 0.62f || loopRoundness(hole) < 0.50f) {
		return false;
	}
	if ((R - r) <= 0.5f * R) {
		return false;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Ring;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = R * scale;
	shape.radius2 = r * scale;
	shape.stroked = 0;
	shape.evenOdd = 1;
	shape.path = ringPathMm(shape.center, shape.radius, shape.radius2);
	return true;
}

bool classifyStar(const std::vector<glm::vec2>& loop, const Work& work, TraceShape& shape) {
	if (loop.size() < 10 || spansWork(loop, work)) {
		return false;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : loop) {
		c += p;
	}
	c /= static_cast<float>(loop.size());
	std::vector<float> rads;
	std::vector<float> angs;
	rads.reserve(loop.size());
	float mean = 0.f;
	for (const auto& p : loop) {
		const glm::vec2 d = p - c;
		const float len = glm::length(d);
		rads.push_back(len);
		angs.push_back(std::atan2(d.y, d.x));
		mean += len;
	}
	mean /= static_cast<float>(loop.size());
	int peaks = 0;
	float outer = 0.f;
	float inner = mean;
	for (size_t i = 0; i < rads.size(); ++i) {
		const float prev = rads[(i + rads.size() - 1) % rads.size()];
		const float next = rads[(i + 1) % rads.size()];
		if (rads[i] > prev && rads[i] >= next && rads[i] > mean * 1.12f) {
			++peaks;
			outer = std::max(outer, rads[i]);
		}
		if (rads[i] < prev && rads[i] <= next && rads[i] < mean * 0.92f) {
			inner = std::min(inner, rads[i]);
		}
	}
	if (peaks < 4 || peaks > 12 || outer < mean * 1.15f || inner > mean * 0.9f) {
		return false;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Star;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = outer * scale;
	shape.radius2 = inner * scale;
	shape.sides = peaks;
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path = starPathMm(shape.center, shape.radius, shape.radius2, peaks, 0.f);
	return true;
}

bool classifyRegular(const std::vector<glm::vec2>& loop, const Work& work, TraceShape& shape) {
	if (loop.size() < 5 || spansWork(loop, work)) {
		return false;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : loop) {
		c += p;
	}
	c /= static_cast<float>(loop.size());
	float meanR = 0.f;
	for (const auto& p : loop) {
		meanR += glm::length(p - c);
	}
	meanR /= static_cast<float>(loop.size());
	if (meanR < 3.f) {
		return false;
	}
	const int tries[] = {3, 5, 6, 8, 10};
	int bestN = 0;
	float bestErr = 1e12f;
	float bestRot = 0.f;
	for (int n : tries) {
		for (int k = 0; k < n; ++k) {
			const float rot = static_cast<float>(k) * 6.2831853f / static_cast<float>(n * 4);
			float err = 0.f;
			for (const auto& p : loop) {
				const float a = std::atan2(p.y - c.y, p.x - c.x) - rot;
				const float step = 6.2831853f / static_cast<float>(n);
				const float snapped = std::round(a / step) * step + rot;
				const glm::vec2 q{c.x + meanR * std::cos(snapped), c.y + meanR * std::sin(snapped)};
				err += glm::length(p - q);
			}
			err /= static_cast<float>(loop.size());
			if (err < bestErr) {
				bestErr = err;
				bestN = n;
				bestRot = rot;
			}
		}
	}
	if (bestN < 3 || bestErr > 0.16f * meanR) {
		return false;
	}
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	shape.kind = ShapeKind::Polygon;
	shape.family = (bestN == 3) ? PolyFamily::Triangle : PolyFamily::Regular;
	shape.sides = bestN;
	shape.center = work.toMm(c.x, c.y);
	shape.radius = meanR * scale;
	shape.rotation = glm::degrees(bestRot);
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.path = regularPolyPathMm(shape.center, shape.radius, bestN, shape.rotation);
	return true;
}

void sortRing(std::vector<glm::vec2>& pts) {
	if (pts.size() < 3) {
		return;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : pts) {
		c += p;
	}
	c /= static_cast<float>(pts.size());
	std::sort(pts.begin(), pts.end(), [&](const glm::vec2& a, const glm::vec2& b) {
		return std::atan2(a.y - c.y, a.x - c.x) < std::atan2(b.y - c.y, b.x - c.x);
	});
}

std::vector<glm::vec2> convexHull(const std::vector<glm::vec2>& pts) {
	if (pts.size() < 3) {
		return pts;
	}
	std::vector<glm::vec2> p = pts;
	std::sort(p.begin(), p.end(), [](const glm::vec2& a, const glm::vec2& b) {
		return a.x < b.x || (a.x == b.x && a.y < b.y);
	});
	auto cross = [](const glm::vec2& o, const glm::vec2& a, const glm::vec2& b) {
		return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
	};
	std::vector<glm::vec2> lower;
	for (const auto& q : p) {
		while (lower.size() >= 2 && cross(lower[lower.size() - 2], lower.back(), q) <= 0.f) {
			lower.pop_back();
		}
		lower.push_back(q);
	}
	std::vector<glm::vec2> upper;
	for (int i = static_cast<int>(p.size()) - 1; i >= 0; --i) {
		const auto& q = p[static_cast<size_t>(i)];
		while (upper.size() >= 2 && cross(upper[upper.size() - 2], upper.back(), q) <= 0.f) {
			upper.pop_back();
		}
		upper.push_back(q);
	}
	lower.pop_back();
	upper.pop_back();
	lower.insert(lower.end(), upper.begin(), upper.end());
	return lower;
}

void reduceHull(std::vector<glm::vec2>& hull, int keep) {
	keep = std::max(3, keep);
	auto cross = [](const glm::vec2& o, const glm::vec2& a, const glm::vec2& b) {
		return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
	};
	const float area = std::abs(shoelace(hull)) + 1e-6f;
	int guard = 0;
	while (static_cast<int>(hull.size()) > keep && guard++ < 16) {
		const int n = static_cast<int>(hull.size());
		int best = -1;
		float bestA = 1e12f;
		for (int i = 0; i < n; ++i) {
			const float a = std::abs(cross(hull[static_cast<size_t>((i + n - 1) % n)],
										   hull[static_cast<size_t>(i)],
										   hull[static_cast<size_t>((i + 1) % n)]));
			if (a < bestA) {
				bestA = a;
				best = i;
			}
		}
		if (best < 0 || bestA > 0.08f * area) {
			break;
		}
		hull.erase(hull.begin() + best);
	}
}

void keepRadialPeaks(std::vector<glm::vec2>& hull, int keep) {
	keep = std::max(3, keep);
	if (static_cast<int>(hull.size()) <= keep) {
		return;
	}
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : hull) {
		c += p;
	}
	c /= static_cast<float>(hull.size());
	std::vector<std::pair<float, glm::vec2>> ranked;
	ranked.reserve(hull.size());
	for (const auto& p : hull) {
		ranked.push_back({glm::length(p - c), p});
	}
	std::sort(ranked.begin(), ranked.end(),
			  [](const auto& a, const auto& b) { return a.first > b.first; });
	if (ranked[static_cast<size_t>(keep - 1)].first <=
		ranked[static_cast<size_t>(keep)].first * 1.08f) {
		return;
	}
	hull.clear();
	for (int i = 0; i < keep; ++i) {
		hull.push_back(ranked[static_cast<size_t>(i)].second);
	}
	sortRing(hull);
}

void collapseHull(std::vector<glm::vec2>& hull) {
	reduceHull(hull, 4);
	int guard = 0;
	bool changed = true;
	while (changed && hull.size() > 3 && guard++ < 16) {
		changed = false;
		const int n = static_cast<int>(hull.size());
		float maxS = 0.f;
		int shortI = 0;
		float shortL = 1e12f;
		for (int i = 0; i < n; ++i) {
			const float e =
				glm::length(hull[static_cast<size_t>((i + 1) % n)] - hull[static_cast<size_t>(i)]);
			maxS = std::max(maxS, e);
			if (e < shortL) {
				shortL = e;
				shortI = i;
			}
		}
		if (maxS > 1e-4f && shortL < 0.18f * maxS) {
			const int nxt = (shortI + 1) % n;
			const glm::vec2 mid =
				0.5f * (hull[static_cast<size_t>(shortI)] + hull[static_cast<size_t>(nxt)]);
			hull[static_cast<size_t>(shortI)] = mid;
			hull.erase(hull.begin() + nxt);
			changed = true;
			continue;
		}
		int flatI = -1;
		float flatA = 0.f;
		for (int i = 0; i < n; ++i) {
			const glm::vec2 prev = hull[static_cast<size_t>((i + n - 1) % n)];
			const glm::vec2 cur = hull[static_cast<size_t>(i)];
			const glm::vec2 next = hull[static_cast<size_t>((i + 1) % n)];
			const glm::vec2 u = glm::normalize(prev - cur);
			const glm::vec2 v = glm::normalize(next - cur);
			const float deg = glm::degrees(std::acos(std::clamp(glm::dot(u, v), -1.f, 1.f)));
			if (deg > flatA) {
				flatA = deg;
				flatI = i;
			}
		}
		if (flatI >= 0 && flatA > 160.f) {
			hull.erase(hull.begin() + flatI);
			changed = true;
		}
	}
}

bool classifyPolyFamily(const std::vector<glm::vec2>& loop, const Work& work, TraceShape& shape) {
	if (loop.size() < 3 || spansWork(loop, work)) {
		return false;
	}
	std::vector<glm::vec2> hull = convexHull(loop);
	if (hull.size() < 3 || hull.size() > 6) {
		std::vector<glm::vec2> simp = loop;
		simplify(simp, std::max(1.6f, 0.08f * perimeter(loop) / static_cast<float>(loop.size())));
		hull = convexHull(simp);
	}
	collapseHull(hull);
	keepRadialPeaks(hull, 4);
	if (hull.size() > 4 && hull.size() <= 16) {
		glm::vec2 pMinSum = hull.front();
		glm::vec2 pMaxSum = hull.front();
		glm::vec2 pMinDif = hull.front();
		glm::vec2 pMaxDif = hull.front();
		for (const auto& p : hull) {
			if (p.x + p.y < pMinSum.x + pMinSum.y) {
				pMinSum = p;
			}
			if (p.x + p.y > pMaxSum.x + pMaxSum.y) {
				pMaxSum = p;
			}
			if (p.x - p.y < pMinDif.x - pMinDif.y) {
				pMinDif = p;
			}
			if (p.x - p.y > pMaxDif.x - pMaxDif.y) {
				pMaxDif = p;
			}
		}
		std::vector<glm::vec2> ext{pMinSum, pMaxDif, pMaxSum, pMinDif};
		sortRing(ext);
		std::vector<glm::vec2> uniq;
		for (const auto& p : ext) {
			if (uniq.empty() || glm::length(p - uniq.back()) > 1.2f) {
				uniq.push_back(p);
			}
		}
		if (uniq.size() >= 3 && glm::length(uniq.front() - uniq.back()) <= 1.2f) {
			uniq.pop_back();
		}
		if (uniq.size() == 3 || uniq.size() == 4) {
			hull = std::move(uniq);
		}
	}
	if (hull.size() < 3 || hull.size() > 4) {
		return false;
	}
	sortRing(hull);
	auto side = [&](int i) {
		return glm::length(hull[static_cast<size_t>((i + 1) % static_cast<int>(hull.size()))] -
						   hull[static_cast<size_t>(i)]);
	};
	auto ang = [&](int i) {
		const int n = static_cast<int>(hull.size());
		const glm::vec2 a = glm::normalize(hull[static_cast<size_t>((i + n - 1) % n)] -
										   hull[static_cast<size_t>(i)]);
		const glm::vec2 b =
			glm::normalize(hull[static_cast<size_t>((i + 1) % n)] - hull[static_cast<size_t>(i)]);
		return glm::degrees(std::acos(std::clamp(glm::dot(a, b), -1.f, 1.f)));
	};
	const float scale = work.drawW / static_cast<float>(std::max(1, work.w));
	glm::vec2 c{0.f, 0.f};
	for (const auto& p : hull) {
		c += p;
	}
	c /= static_cast<float>(hull.size());
	shape.kind = ShapeKind::Polygon;
	shape.stroked = 0;
	shape.evenOdd = 0;
	shape.center = work.toMm(c.x, c.y);
	shape.sides = static_cast<int>(hull.size());
	if (hull.size() == 3) {
		bool right = false;
		for (int i = 0; i < 3; ++i) {
			if (std::abs(ang(i) - 90.f) < 12.f) {
				right = true;
			}
		}
		shape.family = right ? PolyFamily::RightTriangle : PolyFamily::Triangle;
		std::vector<glm::vec2> mm = loopToMm(hull, work);
		shape.path = polyPath(mm);
		return true;
	}
	const float s0 = side(0);
	const float s1 = side(1);
	const float s2 = side(2);
	const float s3 = side(3);
	const float mean = 0.25f * (s0 + s1 + s2 + s3);
	const bool eq = std::abs(s0 - mean) / mean < 0.12f && std::abs(s1 - mean) / mean < 0.12f &&
					std::abs(s2 - mean) / mean < 0.12f && std::abs(s3 - mean) / mean < 0.12f;
	auto parallel = [&](int i, int j) {
		const int n = 4;
		const glm::vec2 a = hull[static_cast<size_t>((i + 1) % n)] - hull[static_cast<size_t>(i)];
		const glm::vec2 b = hull[static_cast<size_t>((j + 1) % n)] - hull[static_cast<size_t>(j)];
		return std::abs(a.x * b.y - a.y * b.x) < 0.18f * (glm::length(a) * glm::length(b) + 1e-4f);
	};
	const bool adjEq = (std::abs(s0 - s1) / mean < 0.12f && std::abs(s2 - s3) / mean < 0.12f) ||
					   (std::abs(s1 - s2) / mean < 0.12f && std::abs(s3 - s0) / mean < 0.12f);
	if (eq && parallel(0, 2) && parallel(1, 3)) {
		shape.family = PolyFamily::Rhombus;
	} else if (adjEq) {
		shape.family = PolyFamily::Kite;
	} else if (parallel(0, 2) && parallel(1, 3)) {
		shape.family = PolyFamily::Parallelogram;
	} else if (parallel(0, 2) || parallel(1, 3)) {
		shape.family = PolyFamily::Trapezium;
	} else {
		shape.family = eq ? PolyFamily::Rhombus : PolyFamily::Kite;
	}
	(void)scale;
	shape.path = polyPath(loopToMm(hull, work));
	return true;
}

void classifyIsland(const std::vector<uint8_t>& fg, const std::vector<glm::vec2>& outer,
					const std::vector<std::vector<glm::vec2>>& holes, const TraceSettings& s,
					const Work& work, TraceShape& shape, int fillStyle) {
	if (holes.size() == 1) {
		if (applyCircularStrokeMm(shape, loopToMm(outer, work), loopToMm(holes.front(), work))) {
			return;
		}
		if (classifyRing(outer, holes.front(), work, shape)) {
			return;
		}
		const float holeFrac = shoelace(holes.front()) / (shoelace(outer) + 1e-6f);
		if (holeFrac > 0.45f &&
			tryStroke(fg, outer, work.w, work.h, s, work, shape, &holes.front())) {
			return;
		}
	}
	std::vector<std::vector<glm::vec2>> useHoles = holes;
	if (fillStyle >= 0) {
		const bool ringHole =
			holes.size() == 1 && shoelace(holes.front()) > 0.12f * shoelace(outer);
		if (!ringHole) {
			useHoles.clear();
		}
	}
	if (useHoles.empty() && classifyLine(outer, s, work, shape)) {
		return;
	}
	const bool strokeFirst = s.preferStroke;
	if (useHoles.empty() && strokeFirst &&
		tryStroke(fg, outer, work.w, work.h, s, work, shape, nullptr)) {
		return;
	}
	if (useHoles.empty() && classifyEllipse(outer, s, work, shape)) {
		return;
	}
	if (useHoles.empty() && !spansWork(outer, work) && classifyRoundRect(outer, s, work, shape)) {
		return;
	}
	if (useHoles.empty() && !spansWork(outer, work) && classifyRect(outer, s, work, shape, true)) {
		return;
	}
	if (useHoles.empty() && !strokeFirst &&
		tryStroke(fg, outer, work.w, work.h, s, work, shape, nullptr)) {
		return;
	}
	if (useHoles.empty() && classifyArc(outer, s, work, shape)) {
		return;
	}
	if (useHoles.empty() && classifyStar(outer, work, shape)) {
		return;
	}
	if (useHoles.empty() && classifyRegular(outer, work, shape)) {
		return;
	}
	if (useHoles.empty() && classifyPolyFamily(outer, work, shape)) {
		return;
	}

	std::vector<uint8_t> island(fg.size(), 0);
	if (work.w > 0 && work.h > 0 && fg.size() >= static_cast<size_t>(work.w * work.h)) {
		int seed = -1;
		const glm::vec2 c = contourCentroid(outer);
		const int cx = std::clamp(static_cast<int>(c.x), 0, work.w - 1);
		const int cy = std::clamp(static_cast<int>(c.y), 0, work.h - 1);
		const int cIdx = cy * work.w + cx;
		if (fg[static_cast<size_t>(cIdx)] != 0 &&
			pointInPoly({static_cast<float>(cx) + 0.5f, static_cast<float>(cy) + 0.5f}, outer)) {
			seed = cIdx;
		}
		if (seed < 0) {
			for (int y = 0; y < work.h && seed < 0; ++y) {
				for (int x = 0; x < work.w && seed < 0; ++x) {
					const size_t i = static_cast<size_t>(y * work.w + x);
					if (fg[i] == 0) {
						continue;
					}
					const glm::vec2 q{static_cast<float>(x) + 0.5f, static_cast<float>(y) + 0.5f};
					if (pointInPoly(q, outer)) {
						bool inHole = false;
						for (const auto& hole : useHoles) {
							if (pointInPoly(q, hole)) {
								inHole = true;
								break;
							}
						}
						if (!inHole) {
							seed = static_cast<int>(i);
						}
					}
				}
			}
		}
		if (seed >= 0) {
			std::vector<int> st;
			st.push_back(seed);
			island[static_cast<size_t>(seed)] = 1;
			while (!st.empty()) {
				const int cur = st.back();
				st.pop_back();
				const int x = cur % work.w;
				const int y = cur / work.w;
				const int nb[4] = {x > 0 ? cur - 1 : -1, x + 1 < work.w ? cur + 1 : -1,
								   y > 0 ? cur - work.w : -1, y + 1 < work.h ? cur + work.h : -1};
				for (int k : nb) {
					if (k < 0 || fg[static_cast<size_t>(k)] == 0 ||
						island[static_cast<size_t>(k)] != 0) {
						continue;
					}
					island[static_cast<size_t>(k)] = 1;
					st.push_back(k);
				}
			}
		}
	}
	if (potraceFgToShape(island, s, work, shape)) {
		return;
	}
	std::vector<std::vector<glm::vec2>> ringsMm;
	ringsMm.push_back(loopToMm(outer, work));
	for (const auto& hole : useHoles) {
		ringsMm.push_back(loopToMm(hole, work));
	}
	shape.kind = ShapeKind::Path;
	shape.path = pathEdit::fitRingsToPath(ringsMm, std::max(0.35f, s.fitError));
	if (shape.path.empty()) {
		appendLoopMm(shape.path, outer, work);
		for (const auto& hole : useHoles) {
			appendLoopMm(shape.path, hole, work);
		}
	}
	if (!useHoles.empty()) {
		shape.evenOdd = 1;
	}
}

void finishPlate(const std::vector<uint8_t>& fg, std::vector<std::vector<glm::vec2>> loops,
				 const TraceSettings& s, const Work& work, TracePlate& plate) {
	std::vector<std::vector<glm::vec2>> kept;
	for (auto& loop : loops) {
		if (shoelace(loop) < s.despeckleArea) {
			continue;
		}
		simplify(loop, std::max(0.35f, s.simplifyTolerance * 0.5f));
		if (loop.size() >= 3) {
			kept.push_back(std::move(loop));
		}
	}
	if (kept.empty()) {
		return;
	}
	std::sort(kept.begin(), kept.end(),
			  [](const auto& a, const auto& b) { return shoelace(a) > shoelace(b); });

	std::vector<char> assigned(kept.size(), 0);
	for (size_t i = 0; i < kept.size(); ++i) {
		if (assigned[i]) {
			continue;
		}
		std::vector<std::vector<glm::vec2>> holes;
		for (size_t j = i + 1; j < kept.size(); ++j) {
			if (assigned[j]) {
				continue;
			}
			if (loopInside(kept[j], kept[i])) {
				holes.push_back(kept[j]);
				assigned[j] = 1;
			}
		}
		assigned[i] = 1;
		TraceShape shape;
		classifyIsland(fg, kept[i], holes, s, work, shape, plate.fillStyle);
		if (!shape.path.empty()) {
			plate.shapes.push_back(std::move(shape));
		}
	}
}

bool pointInPoly(const glm::vec2& p, const std::vector<glm::vec2>& poly) {
	if (poly.size() < 3) {
		return false;
	}
	bool hit = false;
	for (size_t i = 0, j = poly.size() - 1; i < poly.size(); j = i++) {
		const glm::vec2& a = poly[j];
		const glm::vec2& b = poly[i];
		if (((a.y > p.y) != (b.y > p.y)) &&
			(p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y + 1e-8f) + a.x)) {
			hit = !hit;
		}
	}
	return hit;
}

std::vector<std::vector<glm::vec2>> shapeContours(const TraceShape& shape) {
	return path::flattenPathContours(shape.path, 0.35f);
}

std::vector<std::vector<glm::vec2>> plateContours(const TracePlate& plate) {
	std::vector<std::vector<glm::vec2>> out;
	for (const auto& shape : plate.shapes) {
		auto c = shapeContours(shape);
		out.insert(out.end(), std::make_move_iterator(c.begin()), std::make_move_iterator(c.end()));
	}
	return out;
}

bool pointInContours(const glm::vec2& p, const std::vector<std::vector<glm::vec2>>& contours,
					 bool evenOdd) {
	if (contours.empty()) {
		return false;
	}
	if (evenOdd) {
		if (contours[0].size() >= 3 && pointInPoly(p, contours[0])) {
			for (size_t i = 1; i < contours.size(); ++i) {
				if (contours[i].size() >= 3 && pointInPoly(p, contours[i])) {
					return false;
				}
			}
			return true;
		}
		for (size_t i = 1; i < contours.size(); ++i) {
			if (contours[i].size() >= 3 && !loopInside(contours[i], contours[0]) &&
				pointInPoly(p, contours[i])) {
				return true;
			}
		}
		return false;
	}
	for (const auto& c : contours) {
		if (c.size() >= 3 && pointInPoly(p, c)) {
			return true;
		}
	}
	return false;
}

float distToPoly(const glm::vec2& p, const std::vector<glm::vec2>& poly) {
	float best = 1e12f;
	if (poly.size() < 2) {
		return best;
	}
	auto seg = [&](const glm::vec2& a, const glm::vec2& b) {
		const glm::vec2 ab = b - a;
		const float denom = glm::dot(ab, ab) + 1e-8f;
		const float t = std::clamp(glm::dot(p - a, ab) / denom, 0.f, 1.f);
		best = std::min(best, glm::length(p - (a + t * ab)));
	};
	for (size_t i = 1; i < poly.size(); ++i) {
		seg(poly[i - 1], poly[i]);
	}
	seg(poly.back(), poly.front());
	return best;
}

bool shapeContainsMm(const TraceShape& shape, const glm::vec2& q) {
	if (shape.kind == ShapeKind::Ellipse && shape.radius > 0.f && shape.radius2 > 0.f) {
		const glm::vec2 d = q - shape.center;
		const float xr = d.x / shape.radius;
		const float yr = d.y / shape.radius2;
		return xr * xr + yr * yr <= 1.f + 1e-3f;
	}
	if (shape.kind == ShapeKind::Ring && shape.radius > 0.f) {
		const float d = glm::length(q - shape.center);
		return d <= shape.radius + 1e-3f && d >= shape.radius2 - 1e-3f;
	}
	if (shape.kind == ShapeKind::Rect) {
		const glm::vec2 mn = glm::min(shape.rectMin, shape.rectMax);
		const glm::vec2 mx = glm::max(shape.rectMin, shape.rectMax);
		return pointInRoundRect(q, mn, mx, shape.cornerRadius);
	}
	if (shape.stroked) {
		const float half = std::max(0.6f, shape.strokeWidth * 0.5f);
		for (const auto& c : shapeContours(shape)) {
			if (distToPoly(q, c) <= half) {
				return true;
			}
		}
		return false;
	}
	return pointInContours(q, shapeContours(shape), shape.evenOdd != 0);
}

bool plateContainsMm(const TracePlate& plate, const glm::vec2& q) {
	for (const auto& shape : plate.shapes) {
		if (shapeContainsMm(shape, q)) {
			return true;
		}
	}
	return false;
}

void shapeBoundsMm(const TraceShape& shape, glm::vec2& mn, glm::vec2& mx) {
	mn = {1e12f, 1e12f};
	mx = {-1e12f, -1e12f};
	if ((shape.kind == ShapeKind::Ellipse || shape.kind == ShapeKind::Ring ||
		 shape.kind == ShapeKind::Arc) &&
		shape.radius > 0.f) {
		const float rx = shape.radius;
		const float ry = shape.radius2 > 0.f ? shape.radius2 : shape.radius;
		mn = shape.center - glm::vec2{rx, ry};
		mx = shape.center + glm::vec2{rx, ry};
		return;
	}
	if (shape.kind == ShapeKind::Rect) {
		mn = glm::min(shape.rectMin, shape.rectMax);
		mx = glm::max(shape.rectMin, shape.rectMax);
		if (mx.x > mn.x && mx.y > mn.y) {
			return;
		}
	}
	for (const auto& c : shapeContours(shape)) {
		for (const auto& p : c) {
			mn = glm::min(mn, p);
			mx = glm::max(mx, p);
		}
	}
}

void plateBoundsMm(const TracePlate& plate, glm::vec2& mn, glm::vec2& mx) {
	mn = {1e12f, 1e12f};
	mx = {-1e12f, -1e12f};
	bool any = false;
	for (const auto& shape : plate.shapes) {
		glm::vec2 smn;
		glm::vec2 smx;
		shapeBoundsMm(shape, smn, smx);
		if (smx.x < smn.x) {
			continue;
		}
		if (!any) {
			mn = smn;
			mx = smx;
			any = true;
			continue;
		}
		mn = glm::min(mn, smn);
		mx = glm::max(mx, smx);
	}
}

bool enclosingCircle(const std::vector<glm::vec2>& pts, glm::vec2& c, float& r) {
	if (pts.size() < 3) {
		return false;
	}
	int ia = 0;
	int ib = 0;
	float best = 0.f;
	for (int i = 0; i < static_cast<int>(pts.size()); ++i) {
		for (int j = i + 1; j < static_cast<int>(pts.size()); ++j) {
			const float d = glm::length(pts[static_cast<size_t>(i)] - pts[static_cast<size_t>(j)]);
			if (d > best) {
				best = d;
				ia = i;
				ib = j;
			}
		}
	}
	c = 0.5f * (pts[static_cast<size_t>(ia)] + pts[static_cast<size_t>(ib)]);
	r = 0.5f * best;
	for (const auto& p : pts) {
		const float d = glm::length(p - c);
		if (d > r) {
			const float nr = 0.5f * (r + d);
			if (d > 1e-6f) {
				c += (p - c) * ((nr - r) / d);
			}
			r = nr;
		}
	}
	return r > 1e-3f;
}

bool fitCircleLoop(const std::vector<glm::vec2>& pts, glm::vec2& c, float& r) {
	if (pts.size() < 3) {
		return false;
	}
	glm::vec2 mn = pts.front();
	glm::vec2 mx = pts.front();
	c = {0.f, 0.f};
	for (const auto& p : pts) {
		c += p;
		mn = glm::min(mn, p);
		mx = glm::max(mx, p);
	}
	c /= static_cast<float>(pts.size());
	float meanR = 0.f;
	for (const auto& p : pts) {
		meanR += glm::length(p - c);
	}
	meanR /= static_cast<float>(pts.size());
	const float inscribed = 0.5f * std::min(mx.x - mn.x, mx.y - mn.y);
	r = std::min(meanR, inscribed);
	return r > 1e-3f;
}

float loopRoundness(const std::vector<glm::vec2>& pts) {
	const float area = shoelace(pts);
	const float peri = perimeter(pts);
	return (4.f * 3.14159265f * area) / (peri * peri + 1e-6f);
}

bool applyCircularStrokeMm(TraceShape& shape, const std::vector<glm::vec2>& outer,
						   const std::vector<glm::vec2>& hole) {
	glm::vec2 c;
	glm::vec2 ch;
	float R = 0.f;
	float r = 0.f;
	if (!fitCircleLoop(outer, c, R) || !fitCircleLoop(hole, ch, r) || R <= r) {
		return false;
	}
	if ((R - r) > 0.5f * R) {
		return false;
	}
	if (glm::length(c - ch) > 0.25f * R) {
		return false;
	}
	if (loopRoundness(outer) < 0.66f || loopRoundness(hole) < 0.55f) {
		return false;
	}
	shape.kind = ShapeKind::Stroke;
	shape.stroked = 1;
	shape.evenOdd = 0;
	shape.center = c;
	shape.radius = 0.5f * (R + r);
	shape.strokeWidth = std::max(0.35f, R - r);
	shape.path = circlePathMm(c, shape.radius);
	return true;
}

ecs::CPath circlePathMm(const glm::vec2& c, float r) {
	using Cmd = ecs::CPath::Cmd;
	const float k = r * kCircleK;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, {c.x + r, c.y}, {}, {}});
	path.commands.push_back({Cmd::CubicTo, {c.x, c.y + r}, {c.x + r, c.y + k}, {c.x + k, c.y + r}});
	path.commands.push_back({Cmd::CubicTo, {c.x - r, c.y}, {c.x - k, c.y + r}, {c.x - r, c.y + k}});
	path.commands.push_back({Cmd::CubicTo, {c.x, c.y - r}, {c.x - r, c.y - k}, {c.x - k, c.y - r}});
	path.commands.push_back({Cmd::CubicTo, {c.x + r, c.y}, {c.x + k, c.y - r}, {c.x + r, c.y - k}});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

ecs::CPath stadiumPathMm(const glm::vec2& c, float halfAlong, float r, float ang) {
	const float cs = std::cos(ang);
	const float sn = std::sin(ang);
	auto rot = [&](float x, float y) {
		return glm::vec2{c.x + x * cs - y * sn, c.y + x * sn + y * cs};
	};
	const float k = r * kCircleK;
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, rot(halfAlong, -r), {}, {}});
	path.commands.push_back({Cmd::LineTo, rot(-halfAlong, -r), {}, {}});
	path.commands.push_back({Cmd::CubicTo, rot(-halfAlong - r, 0.f), rot(-halfAlong, -r - k),
							 rot(-halfAlong - r - k, 0.f)});
	path.commands.push_back(
		{Cmd::CubicTo, rot(-halfAlong, r), rot(-halfAlong - r, k), rot(-halfAlong, r + k)});
	path.commands.push_back({Cmd::LineTo, rot(halfAlong, r), {}, {}});
	path.commands.push_back({Cmd::CubicTo, rot(halfAlong + r, 0.f), rot(halfAlong, r + k),
							 rot(halfAlong + r + k, 0.f)});
	path.commands.push_back(
		{Cmd::CubicTo, rot(halfAlong, -r), rot(halfAlong + r, -k), rot(halfAlong, -r - k)});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

bool pointInRoundRect(const glm::vec2& q, const glm::vec2& mn, const glm::vec2& mx, float r) {
	if (q.x < mn.x || q.x > mx.x || q.y < mn.y || q.y > mx.y) {
		return false;
	}
	const float rad = std::max(0.f, r);
	if (rad <= 1e-4f) {
		return true;
	}
	if (q.x >= mn.x + rad && q.x <= mx.x - rad) {
		return true;
	}
	if (q.y >= mn.y + rad && q.y <= mx.y - rad) {
		return true;
	}
	glm::vec2 cc;
	if (q.x < mn.x + rad && q.y < mn.y + rad) {
		cc = {mn.x + rad, mn.y + rad};
	} else if (q.x > mx.x - rad && q.y < mn.y + rad) {
		cc = {mx.x - rad, mn.y + rad};
	} else if (q.x > mx.x - rad && q.y > mx.y - rad) {
		cc = {mx.x - rad, mx.y - rad};
	} else {
		cc = {mn.x + rad, mx.y - rad};
	}
	return glm::length(q - cc) <= rad + 1e-3f;
}

ecs::CPath roundRectPathMm(const glm::vec2& mn, const glm::vec2& mx, float r) {
	const float w = mx.x - mn.x;
	const float h = mx.y - mn.y;
	float rad = std::clamp(r, 0.f, 0.5f * std::min(w, h));
	if (rad < 1e-3f) {
		return polyPath({mn, {mx.x, mn.y}, mx, {mn.x, mx.y}});
	}
	const float k = rad * kCircleK;
	using Cmd = ecs::CPath::Cmd;
	ecs::CPath path;
	path.commands.push_back({Cmd::MoveTo, {mn.x + rad, mn.y}, {}, {}});
	path.commands.push_back({Cmd::LineTo, {mx.x - rad, mn.y}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {mx.x, mn.y + rad}, {mx.x - rad + k, mn.y}, {mx.x, mn.y + rad - k}});
	path.commands.push_back({Cmd::LineTo, {mx.x, mx.y - rad}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {mx.x - rad, mx.y}, {mx.x, mx.y - rad + k}, {mx.x - rad + k, mx.y}});
	path.commands.push_back({Cmd::LineTo, {mn.x + rad, mx.y}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {mn.x, mx.y - rad}, {mn.x + rad - k, mx.y}, {mn.x, mx.y - rad + k}});
	path.commands.push_back({Cmd::LineTo, {mn.x, mn.y + rad}, {}, {}});
	path.commands.push_back(
		{Cmd::CubicTo, {mn.x + rad, mn.y}, {mn.x, mn.y + rad - k}, {mn.x + rad - k, mn.y}});
	path.commands.push_back({Cmd::Close, {}, {}, {}});
	return path;
}

float estimateCornerRadius(const std::vector<glm::vec2>& pts, const glm::vec2& mn,
						   const glm::vec2& mx, const std::vector<glm::vec2>* skipCorners) {
	const glm::vec2 corners[4] = {mn, {mx.x, mn.y}, mx, {mn.x, mx.y}};
	const float inv = 1.f / (1.41421356f - 1.f);
	float acc = 0.f;
	int n = 0;
	for (const auto& corner : corners) {
		if (skipCorners) {
			bool skip = false;
			for (const auto& s : *skipCorners) {
				if (glm::length(s - corner) < 1e-3f) {
					skip = true;
					break;
				}
			}
			if (skip) {
				continue;
			}
		}
		float d = 1e12f;
		for (const auto& p : pts) {
			d = std::min(d, glm::length(p - corner));
		}
		if (d < 1e-4f || d > 0.5f * std::min(mx.x - mn.x, mx.y - mn.y)) {
			continue;
		}
		acc += d * inv;
		++n;
	}
	if (n < 1) {
		return 0.f;
	}
	return std::clamp(acc / static_cast<float>(n), 0.f, 0.5f * std::min(mx.x - mn.x, mx.y - mn.y));
}

void squareBounds(glm::vec2& mn, glm::vec2& mx) {
	const glm::vec2 c = 0.5f * (mn + mx);
	const float side = 0.5f * std::max(mx.x - mn.x, mx.y - mn.y);
	mn = c - glm::vec2{side, side};
	mx = c + glm::vec2{side, side};
}

float contactTol(const TracePlate& a, const TracePlate& b, float overrideMm) {
	if (overrideMm > 0.f) {
		return overrideMm;
	}
	glm::vec2 amn, amx, bmn, bmx;
	plateBoundsMm(a, amn, amx);
	plateBoundsMm(b, bmn, bmx);
	const float da = glm::length(amx - amn);
	const float db = glm::length(bmx - bmn);
	return std::max(0.6f, 0.035f * std::max(da, db));
}

bool sharesBoundary(const TracePlate& a, const TracePlate& b, float contactMm) {
	const float tol = contactTol(a, b, contactMm);
	const auto ca = plateContours(a);
	const auto cb = plateContours(b);
	if (ca.empty() || cb.empty()) {
		return false;
	}
	glm::vec2 seedB;
	glm::vec2 bmn, bmx;
	plateBoundsMm(b, bmn, bmx);
	seedB = 0.5f * (bmn + bmx);
	if (plateContainsMm(a, seedB)) {
		return true;
	}
	glm::vec2 amn, amx;
	plateBoundsMm(a, amn, amx);
	if (plateContainsMm(b, 0.5f * (amn + amx))) {
		return true;
	}
	for (const auto& ring : ca) {
		for (const auto& p : ring) {
			for (const auto& other : cb) {
				if (distToPoly(p, other) <= tol) {
					return true;
				}
			}
		}
	}
	return false;
}

bool isPrimitive(const TraceShape& shape) {
	return shape.kind == ShapeKind::Rect || shape.kind == ShapeKind::Ellipse ||
		   shape.kind == ShapeKind::Polygon || shape.kind == ShapeKind::Star ||
		   shape.kind == ShapeKind::Arc || shape.kind == ShapeKind::Ring ||
		   shape.kind == ShapeKind::Capsule;
}

void collectFitPoints(const TraceStack& stack, int plate, int shape, std::vector<glm::vec2>& pts,
					  std::vector<glm::vec2>& coveredCorners, float contactMm) {
	pts.clear();
	coveredCorners.clear();
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return;
	}
	const TracePlate& selfPlate = stack.plates[static_cast<size_t>(plate)];
	if (shape < 0 || shape >= static_cast<int>(selfPlate.shapes.size())) {
		return;
	}
	const TraceShape& self = selfPlate.shapes[static_cast<size_t>(shape)];
	const auto own = shapeContours(self);
	for (const auto& c : own) {
		pts.insert(pts.end(), c.begin(), c.end());
	}
	if (pts.empty()) {
		return;
	}
	glm::vec2 smn, smx;
	shapeBoundsMm(self, smn, smx);
	const float selfArea = std::max(1.f, (smx.x - smn.x) * (smx.y - smn.y));
	const float tol = contactTol(selfPlate, selfPlate, contactMm);
	const glm::vec2 corners[4] = {smn, {smx.x, smn.y}, smx, {smn.x, smx.y}};
	for (int j = 0; j < static_cast<int>(stack.plates.size()); ++j) {
		if (j == plate) {
			continue;
		}
		const TracePlate& other = stack.plates[static_cast<size_t>(j)];
		if (!other.included || other.isField || other.empty()) {
			continue;
		}
		if (!sharesBoundary(selfPlate, other, contactMm)) {
			continue;
		}
		const auto oc = plateContours(other);
		for (const auto& ring : oc) {
			for (const auto& p : ring) {
				bool near = false;
				for (const auto& mine : own) {
					if (distToPoly(p, mine) <= tol * 1.6f) {
						near = true;
						break;
					}
				}
				if (near) {
					pts.push_back(p);
				}
			}
		}
		glm::vec2 omn, omx;
		plateBoundsMm(other, omn, omx);
		const float oArea = std::max(1.f, (omx.x - omn.x) * (omx.y - omn.y));
		const glm::vec2 ocid = 0.5f * (omn + omx);
		if (oArea < selfArea * 1.15f &&
			(shapeContainsMm(self, ocid) || sharesBoundary(selfPlate, other, contactMm))) {
			pts.push_back(omn);
			pts.push_back({omx.x, omn.y});
			pts.push_back(omx);
			pts.push_back({omn.x, omx.y});
		}
		for (const auto& corner : corners) {
			if (plateContainsMm(other, corner)) {
				coveredCorners.push_back(corner);
			}
		}
	}
}

void completeSharedBoundaries(TraceStack& stack, float contactMm) {
	for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
		const auto& plate = stack.plates[static_cast<size_t>(i)];
		if (!plate.included || plate.isField) {
			continue;
		}
		for (int s = 0; s < static_cast<int>(plate.shapes.size()); ++s) {
			if (!isPrimitive(plate.shapes[static_cast<size_t>(s)])) {
				continue;
			}
			retargetCutsWithPrimitive(stack, i, s, contactMm);
		}
	}
}

bool shouldCompleteUnder(const TracePlate& under, const TraceShape& tagged) {
	glm::vec2 seed = tagged.center;
	float reach = tagged.radius;
	if (tagged.kind == ShapeKind::Rect) {
		seed = 0.5f * (tagged.rectMin + tagged.rectMax);
		reach = 0.5f * glm::length(tagged.rectMax - tagged.rectMin);
	} else if (tagged.kind != ShapeKind::Ellipse && tagged.kind != ShapeKind::Ring &&
			   tagged.kind != ShapeKind::Arc) {
		glm::vec2 mn;
		glm::vec2 mx;
		shapeBoundsMm(tagged, mn, mx);
		seed = 0.5f * (mn + mx);
		reach = 0.5f * glm::length(mx - mn);
	}
	if (reach < 1e-3f) {
		return false;
	}
	if (plateContainsMm(under, seed)) {
		return true;
	}
	float minD = 1e12f;
	for (const auto& c : plateContours(under)) {
		minD = std::min(minD, distToPoly(seed, c));
		for (const auto& p : c) {
			minD = std::min(minD, glm::length(p - seed));
		}
	}
	return minD < reach * 1.2f;
}

bool unionKeepsCoverage(const TraceShape& before, const TraceShape& after) {
	glm::vec2 mn;
	glm::vec2 mx;
	shapeBoundsMm(before, mn, mx);
	if (mx.x <= mn.x || mx.y <= mn.y) {
		return true;
	}
	int samples = 0;
	int inside = 0;
	for (int j = 0; j < 5; ++j) {
		for (int i = 0; i < 5; ++i) {
			const float u = (static_cast<float>(i) + 0.5f) / 5.f;
			const float v = (static_cast<float>(j) + 0.5f) / 5.f;
			const glm::vec2 q{mn.x + u * (mx.x - mn.x), mn.y + v * (mx.y - mn.y)};
			if (!shapeContainsMm(before, q)) {
				continue;
			}
			++samples;
			if (shapeContainsMm(after, q)) {
				++inside;
			}
		}
	}
	return samples < 1 || inside * 4 >= samples * 3;
}

void unionPrimitiveInto(TraceShape& under, const TraceShape& extra) {
	const TraceShape original = under;
	glm::vec2 mn;
	glm::vec2 mx;
	glm::vec2 mn2;
	glm::vec2 mx2;
	shapeBoundsMm(under, mn, mx);
	shapeBoundsMm(extra, mn2, mx2);
	if (mx.x < mn.x || mx2.x < mn2.x) {
		return;
	}
	mn = glm::min(mn, mn2) - glm::vec2{2.f, 2.f};
	mx = glm::max(mx, mx2) + glm::vec2{2.f, 2.f};
	const float spanX = std::max(4.f, mx.x - mn.x);
	const float spanY = std::max(4.f, mx.y - mn.y);
	const float scale = 192.f / std::max(spanX, spanY);
	const int gw = std::max(8, static_cast<int>(std::ceil(spanX * scale)));
	const int gh = std::max(8, static_cast<int>(std::ceil(spanY * scale)));
	std::vector<uint8_t> fg(static_cast<size_t>(gw * gh), 0);
	for (int y = 0; y < gh; ++y) {
		for (int x = 0; x < gw; ++x) {
			const glm::vec2 q{
				mn.x + (static_cast<float>(x) + 0.5f) * spanX / static_cast<float>(gw),
				mn.y + (static_cast<float>(y) + 0.5f) * spanY / static_cast<float>(gh)};
			if (shapeContainsMm(under, q) || shapeContainsMm(extra, q)) {
				fg[static_cast<size_t>(y * gw + x)] = 1;
			}
		}
	}
	auto loops = marchingLoops(fg, gw, gh);
	std::vector<std::vector<glm::vec2>> rings;
	for (auto& loop : loops) {
		for (auto& p : loop) {
			p.x = mn.x + p.x * spanX / static_cast<float>(gw);
			p.y = mn.y + p.y * spanY / static_cast<float>(gh);
		}
		simplify(loop, std::max(0.15f, 0.35f * spanX / static_cast<float>(gw)));
		if (loop.size() >= 3 && shoelace(loop) > 1.f) {
			rings.push_back(std::move(loop));
		}
	}
	if (rings.empty()) {
		return;
	}
	std::sort(rings.begin(), rings.end(),
			  [](const auto& a, const auto& b) { return shoelace(a) > shoelace(b); });
	TraceShape next = under;
	const bool wasRound = original.kind == ShapeKind::Ellipse || original.kind == ShapeKind::Ring;
	if (rings.size() == 1 && wasRound) {
		glm::vec2 c;
		float r = 0.f;
		const float area = shoelace(rings[0]);
		const float peri = perimeter(rings[0]);
		const float circ = (4.f * 3.14159265f * area) / (peri * peri + 1e-6f);
		if (circ >= 0.78f && enclosingCircle(rings[0], c, r)) {
			next.kind = ShapeKind::Ellipse;
			next.center = c;
			next.radius = r;
			next.radius2 = r;
			next.evenOdd = 0;
			next.stroked = 0;
			next.path = circlePathMm(c, r);
			if (unionKeepsCoverage(original, next)) {
				under = std::move(next);
			}
			return;
		}
	}
	next.kind = ShapeKind::Path;
	next.stroked = 0;
	next.evenOdd = rings.size() > 1 ? 1 : 0;
	Work work;
	work.w = gw;
	work.h = gh;
	work.drawX = mn.x;
	work.drawY = mn.y;
	work.drawW = spanX;
	work.drawH = spanY;
	TraceSettings ps;
	ps.despeckleArea = 2.f;
	if (!potraceFgToShape(fg, ps, work, next)) {
		next.path = {};
		for (const auto& ring : rings) {
			ecs::CPath piece = polyPath(ring);
			next.path.commands.insert(next.path.commands.end(), piece.commands.begin(),
									  piece.commands.end());
		}
	}
	if (unionKeepsCoverage(original, next)) {
		under = std::move(next);
	}
}

int nearestShape(const TracePlate& plate, const glm::vec2& seed) {
	int best = -1;
	float bestD = 1e12f;
	for (int i = 0; i < static_cast<int>(plate.shapes.size()); ++i) {
		const auto& shape = plate.shapes[static_cast<size_t>(i)];
		if (shapeContainsMm(shape, seed)) {
			return i;
		}
		glm::vec2 mn;
		glm::vec2 mx;
		shapeBoundsMm(shape, mn, mx);
		const glm::vec2 c = 0.5f * (mn + mx);
		const float d = glm::length(c - seed);
		if (d < bestD) {
			bestD = d;
			best = i;
		}
	}
	return best;
}

glm::vec2 primitiveSeed(const TraceShape& shape) {
	if (shape.kind == ShapeKind::Ellipse || shape.kind == ShapeKind::Ring ||
		shape.kind == ShapeKind::Arc || shape.kind == ShapeKind::Star ||
		shape.kind == ShapeKind::Polygon) {
		return shape.center;
	}
	if (shape.kind == ShapeKind::Rect) {
		return 0.5f * (shape.rectMin + shape.rectMax);
	}
	glm::vec2 mn;
	glm::vec2 mx;
	shapeBoundsMm(shape, mn, mx);
	return 0.5f * (mn + mx);
}

void completeOccupiedHoles(TraceStack& stack, bool promoteCircular) {
	for (int i = 0; i < static_cast<int>(stack.plates.size()); ++i) {
		TracePlate& plate = stack.plates[static_cast<size_t>(i)];
		if (!plate.included || plate.isField) {
			continue;
		}
		for (auto& shape : plate.shapes) {
			if (shape.stroked || !shape.evenOdd) {
				continue;
			}
			const auto contours = shapeContours(shape);
			if (contours.size() < 2) {
				continue;
			}
			int outer = 0;
			float bestA = -1.f;
			for (int c = 0; c < static_cast<int>(contours.size()); ++c) {
				const float a = shoelace(contours[static_cast<size_t>(c)]);
				if (a > bestA) {
					bestA = a;
					outer = c;
				}
			}
			// Drop only holes a later filled ink sits in. Largest ring is the outer
			// - flatten order is not a contract.
			std::vector<uint8_t> occupied(contours.size(), 0);
			bool any = false;
			for (int h = 0; h < static_cast<int>(contours.size()); ++h) {
				if (h == outer) {
					continue;
				}
				const auto& hole = contours[static_cast<size_t>(h)];
				if (hole.size() < 3) {
					occupied[static_cast<size_t>(h)] = 1;
					any = true;
					continue;
				}
				const float holeA = shoelace(hole);
				const float holeP = perimeter(hole);
				const float holeCirc = (4.f * 3.14159265f * holeA) / (holeP * holeP + 1e-6f);
				if (!loopInside(hole, contours[static_cast<size_t>(outer)]) || holeCirc < 0.40f ||
					holeA < 0.04f * bestA) {
					occupied[static_cast<size_t>(h)] = 1;
					any = true;
					continue;
				}
				const glm::vec2 mid = contourCentroid(hole);
				for (int j = i + 1; j < static_cast<int>(stack.plates.size()); ++j) {
					const TracePlate& later = stack.plates[static_cast<size_t>(j)];
					if (!later.included || later.isField || later.empty()) {
						continue;
					}
					if (plateContainsMm(later, mid)) {
						occupied[static_cast<size_t>(h)] = 1;
						any = true;
						break;
					}
					for (const auto& laterShape : later.shapes) {
						if (laterShape.stroked) {
							continue;
						}
						const glm::vec2 seed = primitiveSeed(laterShape);
						if (pointInPoly(seed, hole) || shapeContainsMm(laterShape, mid)) {
							occupied[static_cast<size_t>(h)] = 1;
							any = true;
							break;
						}
					}
					if (occupied[static_cast<size_t>(h)]) {
						break;
					}
				}
			}
			if (!any) {
				continue;
			}
			const int hole0 = outer == 0 ? 1 : 0;
			if (promoteCircular && contours.size() == 2 && occupied[static_cast<size_t>(hole0)] &&
				applyCircularStrokeMm(shape, contours[static_cast<size_t>(outer)],
									  contours[static_cast<size_t>(hole0)])) {
				continue;
			}
			if (promoteCircular && shape.kind == ShapeKind::Ring && contours.size() == 2 &&
				occupied[static_cast<size_t>(hole0)]) {
				shape.kind = ShapeKind::Ellipse;
				shape.radius2 = shape.radius;
				shape.evenOdd = 0;
				shape.stroked = 0;
				shape.path = ellipsePathMm(shape.center, shape.radius, shape.radius);
				continue;
			}
			std::vector<std::vector<glm::vec2>> rings;
			rings.push_back(contours[static_cast<size_t>(outer)]);
			for (int h = 0; h < static_cast<int>(contours.size()); ++h) {
				if (h != outer && !occupied[static_cast<size_t>(h)]) {
					rings.push_back(contours[static_cast<size_t>(h)]);
				}
			}
			shape.kind = ShapeKind::Path;
			shape.evenOdd = rings.size() > 1 ? 1 : 0;
			const auto parts = splitSubpaths(shape.path);
			if (parts.size() == contours.size() && outer >= 0 &&
				outer < static_cast<int>(parts.size())) {
				ecs::CPath kept = parts[static_cast<size_t>(outer)];
				for (int h = 0; h < static_cast<int>(contours.size()); ++h) {
					if (h != outer && !occupied[static_cast<size_t>(h)] &&
						h < static_cast<int>(parts.size())) {
						appendPath(kept, parts[static_cast<size_t>(h)]);
					}
				}
				if (!kept.empty()) {
					shape.path = std::move(kept);
					continue;
				}
			}
			if (!rings.empty() && !rings[0].empty()) {
				glm::vec2 mn = rings[0][0];
				glm::vec2 mx = rings[0][0];
				for (const auto& ring : rings) {
					for (const auto& p : ring) {
						mn = glm::min(mn, p);
						mx = glm::max(mx, p);
					}
				}
				mn -= glm::vec2{2.f, 2.f};
				mx += glm::vec2{2.f, 2.f};
				const float spanX = std::max(4.f, mx.x - mn.x);
				const float spanY = std::max(4.f, mx.y - mn.y);
				const float scale = 384.f / std::max(spanX, spanY);
				const int gw = std::max(8, static_cast<int>(std::ceil(spanX * scale)));
				const int gh = std::max(8, static_cast<int>(std::ceil(spanY * scale)));
				std::vector<uint8_t> mask(static_cast<size_t>(gw * gh), 0);
				for (int y = 0; y < gh; ++y) {
					for (int x = 0; x < gw; ++x) {
						const glm::vec2 q{
							mn.x + (static_cast<float>(x) + 0.5f) * spanX / static_cast<float>(gw),
							mn.y + (static_cast<float>(y) + 0.5f) * spanY / static_cast<float>(gh)};
						int wind = 0;
						for (const auto& ring : rings) {
							if (pointInPoly(q, ring)) {
								++wind;
							}
						}
						if ((wind & 1) != 0) {
							mask[static_cast<size_t>(y * gw + x)] = 1;
						}
					}
				}
				Work work;
				work.w = gw;
				work.h = gh;
				work.drawX = mn.x;
				work.drawY = mn.y;
				work.drawW = spanX;
				work.drawH = spanY;
				TraceSettings ps;
				ps.despeckleArea = 2.f;
				TraceShape tmp = shape;
				if (potraceFgToShape(mask, ps, work, tmp)) {
					shape.path = std::move(tmp.path);
					shape.evenOdd = tmp.evenOdd;
					continue;
				}
			}
			ecs::CPath rebuilt;
			if (rings.size() == 1) {
				rebuilt = polyPath(rings[0]);
			} else {
				rebuilt = pathEdit::fitRingsToPath(rings, 1.2f);
			}
			if (rebuilt.empty()) {
				rebuilt = polyPath(rings[0]);
				for (size_t h = 1; h < rings.size(); ++h) {
					const ecs::CPath ringPath = polyPath(rings[h]);
					rebuilt.commands.insert(rebuilt.commands.end(), ringPath.commands.begin(),
											ringPath.commands.end());
				}
			}
			shape.path = std::move(rebuilt);
		}
	}
}

void appendPath(ecs::CPath& dst, const ecs::CPath& src) {
	dst.commands.insert(dst.commands.end(), src.commands.begin(), src.commands.end());
}

void outlinePlatePotrace(const std::vector<uint8_t>& fg, const TraceSettings& s, const Work& work,
						 TracePlate& plate) {
	if (work.w < 1 || work.h < 1 || fg.size() < static_cast<size_t>(work.w * work.h) ||
		work.drawW <= 0.f || work.drawH <= 0.f) {
		return;
	}
	ecs::CWorkingRaster wr;
	wr.w = work.w;
	wr.h = work.h;
	wr.drawX = work.drawX;
	wr.drawY = work.drawY;
	wr.drawW = work.drawW;
	wr.drawH = work.drawH;
	wr.grey.assign(static_cast<size_t>(work.w * work.h), 255);
	for (size_t i = 0; i < wr.grey.size(); ++i) {
		if (fg[i]) {
			wr.grey[i] = 0;
		}
	}

	ecs::PotraceSettings ps;
	ps.outputPolylines = s.outputPolylines;
	ps.traceHoles = s.traceHoles;
	ps.turdsize = std::max(0, s.turdsize);
	ps.alphamax = s.alphamax;
	ps.opticurve = s.opticurve;
	ps.opttolerance = s.opttolerance;
	ps.curveResolution = s.curveResolution;

	ecs::CPaths bag;
	finders::runPotrace(wr, ps, bag);
	if (bag.paths.empty()) {
		return;
	}

	struct Island {
		ecs::CPath path;
		std::vector<glm::vec2> loop;
		float area = 0.f;
	};
	std::vector<Island> islands;
	islands.reserve(bag.paths.size());
	for (auto& path : bag.paths) {
		if (path.empty()) {
			continue;
		}
		auto contours = path::flattenPathContours(path, 0.35f);
		if (contours.empty() || contours.front().size() < 3) {
			continue;
		}
		Island isl;
		isl.path = std::move(path);
		isl.loop = std::move(contours.front());
		isl.area = shoelace(isl.loop);
		if (isl.area < s.despeckleArea) {
			continue;
		}
		islands.push_back(std::move(isl));
	}
	std::sort(islands.begin(), islands.end(),
			  [](const Island& a, const Island& b) { return a.area > b.area; });

	std::vector<char> used(islands.size(), 0);
	for (size_t i = 0; i < islands.size(); ++i) {
		if (used[i]) {
			continue;
		}
		TraceShape shape;
		shape.kind = ShapeKind::Path;
		shape.path = std::move(islands[i].path);
		for (size_t j = i + 1; j < islands.size(); ++j) {
			if (used[j]) {
				continue;
			}
			const glm::vec2 mid = contourCentroid(islands[j].loop);
			if (pointInPoly(mid, islands[i].loop) && loopInside(islands[j].loop, islands[i].loop)) {
				appendPath(shape.path, islands[j].path);
				shape.evenOdd = 1;
				used[j] = 1;
				continue;
			}
			const float ar = islands[i].area > 1e-6f ? islands[j].area / islands[i].area : 0.f;
			if (ar > 0.88f && pointInPoly(mid, islands[i].loop)) {
				used[j] = 1;
			}
		}
		used[i] = 1;
		if (!shape.path.empty()) {
			plate.shapes.push_back(std::move(shape));
		}
	}
}

bool potraceFgToShape(const std::vector<uint8_t>& fg, const TraceSettings& s, const Work& work,
					  TraceShape& shape) {
	TracePlate tmp;
	outlinePlatePotrace(fg, s, work, tmp);
	if (tmp.shapes.empty()) {
		return false;
	}
	shape = std::move(tmp.shapes.front());
	shape.kind = ShapeKind::Path;
	shape.stroked = 0;
	if (tmp.shapes.size() > 1) {
		for (size_t i = 1; i < tmp.shapes.size(); ++i) {
			appendPath(shape.path, tmp.shapes[i].path);
			shape.evenOdd = 1;
		}
	}
	return !shape.path.empty();
}

bool potraceExistingShape(TraceShape& shape) {
	glm::vec2 mn;
	glm::vec2 mx;
	shapeBoundsMm(shape, mn, mx);
	if (mx.x <= mn.x || mx.y <= mn.y) {
		return false;
	}
	mn -= glm::vec2{2.f, 2.f};
	mx += glm::vec2{2.f, 2.f};
	const float spanX = std::max(4.f, mx.x - mn.x);
	const float spanY = std::max(4.f, mx.y - mn.y);
	const float scale = 384.f / std::max(spanX, spanY);
	const int gw = std::max(8, static_cast<int>(std::ceil(spanX * scale)));
	const int gh = std::max(8, static_cast<int>(std::ceil(spanY * scale)));
	std::vector<uint8_t> fg(static_cast<size_t>(gw * gh), 0);
	for (int y = 0; y < gh; ++y) {
		for (int x = 0; x < gw; ++x) {
			const glm::vec2 q{
				mn.x + (static_cast<float>(x) + 0.5f) * spanX / static_cast<float>(gw),
				mn.y + (static_cast<float>(y) + 0.5f) * spanY / static_cast<float>(gh)};
			if (shapeContainsMm(shape, q)) {
				fg[static_cast<size_t>(y * gw + x)] = 1;
			}
		}
	}
	Work work;
	work.w = gw;
	work.h = gh;
	work.drawX = mn.x;
	work.drawY = mn.y;
	work.drawW = spanX;
	work.drawH = spanY;
	TraceSettings ps;
	ps.despeckleArea = 2.f;
	TraceShape next = shape;
	if (!potraceFgToShape(fg, ps, work, next)) {
		return false;
	}
	shape = std::move(next);
	return true;
}

std::vector<ecs::CPath> splitSubpaths(const ecs::CPath& path) {
	std::vector<ecs::CPath> out;
	ecs::CPath cur;
	using Cmd = ecs::CPath::Cmd;
	for (const auto& cmd : path.commands) {
		if (cmd.type == Cmd::MoveTo && !cur.empty()) {
			out.push_back(std::move(cur));
			cur = {};
		}
		cur.commands.push_back(cmd);
	}
	if (!cur.empty()) {
		out.push_back(std::move(cur));
	}
	return out;
}

glm::vec2 contourCentroid(const std::vector<glm::vec2>& pts) {
	glm::vec2 c{0.f, 0.f};
	if (pts.empty()) {
		return c;
	}
	for (const auto& p : pts) {
		c += p;
	}
	return c / static_cast<float>(pts.size());
}

bool contourEdgesClose(const std::vector<glm::vec2>& hole, const TraceShape& tagged, float tol) {
	if (hole.size() < 3) {
		return false;
	}
	const auto tc = shapeContours(tagged);
	if (tc.empty()) {
		return false;
	}
	int near = 0;
	for (const auto& p : hole) {
		for (const auto& ring : tc) {
			if (distToPoly(p, ring) <= tol) {
				++near;
				break;
			}
		}
	}
	return near * 2 >= static_cast<int>(hole.size());
}

bool contourMatchesPrimitive(const std::vector<glm::vec2>& hole, const TraceShape& tagged,
							 float tol) {
	if (hole.size() < 3 || !contourEdgesClose(hole, tagged, tol)) {
		return false;
	}
	const glm::vec2 seed = primitiveSeed(tagged);
	if (pointInPoly(seed, hole)) {
		return true;
	}
	const glm::vec2 mid = contourCentroid(hole);
	return shapeContainsMm(tagged, mid);
}

bool hasMatchingHole(const TraceShape& other, const TraceShape& tagged, float tol) {
	if (!other.evenOdd) {
		return false;
	}
	const auto contours = shapeContours(other);
	if (contours.size() < 2) {
		return false;
	}
	for (size_t i = 1; i < contours.size(); ++i) {
		if (contourMatchesPrimitive(contours[i], tagged, tol)) {
			return true;
		}
	}
	return false;
}

void retargetCut(TraceShape& other, const TraceShape& tagged, float tol) {
	if (tagged.path.empty() || !other.evenOdd) {
		return;
	}
	auto subs = splitSubpaths(other.path);
	if (subs.empty()) {
		other.path = tagged.path;
		other.evenOdd = 1;
		other.kind = ShapeKind::Path;
		return;
	}
	int biggest = 0;
	float bestA = -1.f;
	std::vector<std::vector<glm::vec2>> flat(subs.size());
	for (int i = 0; i < static_cast<int>(subs.size()); ++i) {
		flat[static_cast<size_t>(i)] = path::flattenPath(subs[static_cast<size_t>(i)], 0.35f);
		const float a = shoelace(flat[static_cast<size_t>(i)]);
		if (a > bestA) {
			bestA = a;
			biggest = i;
		}
	}
	ecs::CPath rebuilt;
	for (int i = 0; i < static_cast<int>(subs.size()); ++i) {
		if (i != biggest && contourMatchesPrimitive(flat[static_cast<size_t>(i)], tagged, tol)) {
			continue;
		}
		appendPath(rebuilt, subs[static_cast<size_t>(i)]);
	}
	appendPath(rebuilt, tagged.path);
	other.path = std::move(rebuilt);
	other.evenOdd = 1;
	other.kind = ShapeKind::Path;
}

void retargetCutsWithPrimitive(TraceStack& stack, int plate, int shape, float contactMm) {
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return;
	}
	const TracePlate& taggedPlate = stack.plates[static_cast<size_t>(plate)];
	if (taggedPlate.isField || shape < 0 || shape >= static_cast<int>(taggedPlate.shapes.size())) {
		return;
	}
	const TraceShape tagged = taggedPlate.shapes[static_cast<size_t>(shape)];
	if (!isPrimitive(tagged)) {
		return;
	}
	for (int j = 0; j < static_cast<int>(stack.plates.size()); ++j) {
		if (j == plate) {
			continue;
		}
		TracePlate& other = stack.plates[static_cast<size_t>(j)];
		if (other.isField || !other.included || other.empty()) {
			continue;
		}
		const float tol = contactTol(other, taggedPlate, contactMm);
		bool cut = false;
		for (auto& otherShape : other.shapes) {
			if (hasMatchingHole(otherShape, tagged, tol)) {
				retargetCut(otherShape, tagged, tol);
				cut = true;
			}
		}
		if (cut) {
			continue;
		}
		if (j < plate && shouldCompleteUnder(other, tagged)) {
			const float touchTol = contactTol(other, taggedPlate, contactMm);
			int ui = -1;
			for (int si = 0; si < static_cast<int>(other.shapes.size()); ++si) {
				const auto& cand = other.shapes[static_cast<size_t>(si)];
				if (shapeContainsMm(cand, primitiveSeed(tagged)) ||
					shapeContainsMm(tagged, primitiveSeed(cand))) {
					ui = si;
					break;
				}
				const auto own = shapeContours(cand);
				const auto tc = shapeContours(tagged);
				bool touch = false;
				for (const auto& ring : own) {
					for (const auto& p : ring) {
						for (const auto& otherRing : tc) {
							if (distToPoly(p, otherRing) <= touchTol) {
								touch = true;
								break;
							}
						}
						if (touch) {
							break;
						}
					}
					if (touch) {
						break;
					}
				}
				if (touch) {
					ui = si;
					break;
				}
			}
			if (ui >= 0) {
				unionPrimitiveInto(other.shapes[static_cast<size_t>(ui)], tagged);
			}
		}
	}
}

void stampShapeOnWork(const TraceShape& shape, const Work& img, std::vector<uint8_t>& mask) {
	if (shape.kind == ShapeKind::Ellipse && shape.radius > 0.f) {
		const glm::vec2 c = img.toPx(shape.center.x, shape.center.y);
		const float rx = shape.radius *
						 (static_cast<float>(std::max(1, img.w - 1)) / std::max(1e-6f, img.drawW));
		const float ry = (shape.radius2 > 0.f ? shape.radius2 : shape.radius) *
						 (static_cast<float>(std::max(1, img.w - 1)) / std::max(1e-6f, img.drawW));
		const int x0 = std::max(0, static_cast<int>(c.x - rx - 1.f));
		const int y0 = std::max(0, static_cast<int>(c.y - ry - 1.f));
		const int x1 = std::min(img.w, static_cast<int>(c.x + rx + 2.f));
		const int y1 = std::min(img.h, static_cast<int>(c.y + ry + 2.f));
		for (int y = y0; y < y1; ++y) {
			for (int x = x0; x < x1; ++x) {
				const float dx = (static_cast<float>(x) + 0.5f - c.x) / std::max(1e-4f, rx);
				const float dy = (static_cast<float>(y) + 0.5f - c.y) / std::max(1e-4f, ry);
				if (dx * dx + dy * dy <= 1.f) {
					mask[static_cast<size_t>(y * img.w + x)] = 1;
				}
			}
		}
		return;
	}
	if (shape.kind == ShapeKind::Rect) {
		const glm::vec2 mn = glm::min(shape.rectMin, shape.rectMax);
		const glm::vec2 mx = glm::max(shape.rectMin, shape.rectMax);
		if (shape.cornerRadius > 1e-4f) {
			for (int y = 0; y < img.h; ++y) {
				for (int x = 0; x < img.w; ++x) {
					if (pointInRoundRect(
							img.toMm(static_cast<float>(x) + 0.5f, static_cast<float>(y) + 0.5f),
							mn, mx, shape.cornerRadius)) {
						mask[static_cast<size_t>(y * img.w + x)] = 1;
					}
				}
			}
			return;
		}
	}
	if (shape.kind == ShapeKind::Rect) {
		const glm::vec2 a = img.toPx(shape.rectMin.x, shape.rectMin.y);
		const glm::vec2 b = img.toPx(shape.rectMax.x, shape.rectMax.y);
		const int x0 = std::max(0, static_cast<int>(std::floor(std::min(a.x, b.x))));
		const int y0 = std::max(0, static_cast<int>(std::floor(std::min(a.y, b.y))));
		const int x1 = std::min(img.w, static_cast<int>(std::ceil(std::max(a.x, b.x))));
		const int y1 = std::min(img.h, static_cast<int>(std::ceil(std::max(a.y, b.y))));
		if (x1 > x0 && y1 > y0) {
			for (int y = y0; y < y1; ++y) {
				for (int x = x0; x < x1; ++x) {
					mask[static_cast<size_t>(y * img.w + x)] = 1;
				}
			}
			return;
		}
	}
	const auto contours = shapeContours(shape);
	if (contours.empty()) {
		return;
	}
	const bool evenOdd = shape.evenOdd != 0;
	for (int y = 0; y < img.h; ++y) {
		for (int x = 0; x < img.w; ++x) {
			if (pointInContours(
					img.toMm(static_cast<float>(x) + 0.5f, static_cast<float>(y) + 0.5f), contours,
					evenOdd)) {
				mask[static_cast<size_t>(y * img.w + x)] = 1;
			}
		}
	}
}

void stampPlateOnWork(const TracePlate& plate, const Work& img, std::vector<uint8_t>& mask) {
	const int nPx = img.w * img.h;
	mask.assign(static_cast<size_t>(nPx), 0);
	if (nPx < 1) {
		return;
	}
	for (const auto& shape : plate.shapes) {
		stampShapeOnWork(shape, img, mask);
	}
}

void collectLockedUnder(const TraceStack& kept, const Work& img, const std::vector<uint8_t>& labels,
						int nLab, int field, std::vector<std::vector<uint8_t>>& extra) {
	extra.assign(static_cast<size_t>(std::max(0, nLab)), {});
	if (nLab < 1 || img.w < 2 || img.h < 2) {
		return;
	}
	const int nPx = img.w * img.h;
	for (const auto& plate : kept.plates) {
		if (!plate.locked || !plate.included || plate.isField) {
			continue;
		}
		bool primitive = false;
		for (const auto& shape : plate.shapes) {
			if (isPrimitive(shape)) {
				primitive = true;
				break;
			}
		}
		if (!primitive) {
			continue;
		}
		std::vector<uint8_t> mask;
		stampPlateOnWork(plate, img, mask);
		std::vector<int> touch(static_cast<size_t>(nLab), 0);
		for (int y = 0; y < img.h; ++y) {
			for (int x = 0; x < img.w; ++x) {
				if (mask[static_cast<size_t>(y * img.w + x)] == 0) {
					continue;
				}
				const int nbs[4][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
				for (const auto& nb : nbs) {
					const int nx = x + nb[0];
					const int ny = y + nb[1];
					if (nx < 0 || ny < 0 || nx >= img.w || ny >= img.h) {
						continue;
					}
					if (mask[static_cast<size_t>(ny * img.w + nx)] != 0) {
						continue;
					}
					const int lab = labels[static_cast<size_t>(ny * img.w + nx)];
					if (lab >= 0 && lab < nLab && lab != field) {
						++touch[static_cast<size_t>(lab)];
					}
				}
			}
		}
		int best = -1;
		int bestN = 0;
		for (int lab = 0; lab < nLab; ++lab) {
			if (touch[static_cast<size_t>(lab)] > bestN) {
				bestN = touch[static_cast<size_t>(lab)];
				best = lab;
			}
		}
		if (best < 0 || bestN < 6) {
			continue;
		}
		auto& dst = extra[static_cast<size_t>(best)];
		if (dst.empty()) {
			dst.assign(static_cast<size_t>(nPx), 0);
		}
		for (int i = 0; i < nPx; ++i) {
			if (mask[static_cast<size_t>(i)]) {
				dst[static_cast<size_t>(i)] = 1;
			}
		}
	}
}

int runStackWork(Work img, TraceSettings s, TraceStack& stack, Progress* progress,
				 const TraceStack* reserved) {
	TraceStack kept;
	std::vector<glm::vec4> lockOff;
	bool haveLockedField = false;
	collectLocked(reserved, kept, lockOff, haveLockedField);
	stack.clear();
	auto splice = [&]() {
		TraceStack fresh = std::move(stack);
		stack.plates = std::move(kept.plates);
		stack.plates.insert(stack.plates.end(), std::make_move_iterator(fresh.plates.begin()),
							std::make_move_iterator(fresh.plates.end()));
		reassignZ(stack);
		return static_cast<int>(stack.plates.size());
	};
	if (img.w < 2 || img.h < 2) {
		return splice();
	}
	tickProgress(progress, "Filters", 0.12f);
	if (cancelled(progress)) {
		return splice();
	}
	if (s.invert) {
		for (size_t i = 0; i < img.rgba.size(); i += 4) {
			img.rgba[i] = static_cast<uint8_t>(255 - img.rgba[i]);
			img.rgba[i + 1] = static_cast<uint8_t>(255 - img.rgba[i + 1]);
			img.rgba[i + 2] = static_cast<uint8_t>(255 - img.rgba[i + 2]);
		}
	}
	boxBlur(img, std::min(s.blurRadius, 4.f));
	punchLockedOn(img, kept, s.satFloor);
	tickProgress(progress, "Select", 0.22f);
	if (cancelled(progress)) {
		return splice();
	}

	std::vector<uint8_t> labels;
	std::vector<glm::vec4> colors;
	const int want = std::clamp(s.inkCount > 0 ? s.inkCount : s.posterizeLevels, 2, 8);
	if (s.hueDetect) {
		floodSelectInks(img, want, s.satFloor, s.despeckleArea, labels, colors);
	} else {
		kmeansRgb(img, want, labels, colors);
	}
	speckleClean(labels, img.w, img.h);
	maskTransparentLabels(img, labels);
	mergeLockOffInks(labels, colors, lockOff, s.satFloor);
	const std::vector<uint8_t> raw = labels;
	tickProgress(progress, "Field", 0.45f);
	if (cancelled(progress)) {
		return splice();
	}

	const int nLab = static_cast<int>(colors.size());
	if (nLab <= 0) {
		return splice();
	}
	const int field = findField(labels, img.w, img.h, nLab);
	const bool skipField = !s.keepBackground || s.dropBackground || haveLockedField;
	int z = 0;
	if (!skipField) {
		TracePlate plate;
		plate.color = colors[static_cast<size_t>(field)];
		plate.z = z++;
		plate.isField = true;
		TraceShape fieldShape;
		fieldShape.kind = ShapeKind::Rect;
		fieldShape.rectMin = {img.drawX, img.drawY};
		fieldShape.rectMax = {img.drawX + img.drawW, img.drawY + img.drawH};
		fieldShape.path = polyPath({fieldShape.rectMin,
									{fieldShape.rectMax.x, fieldShape.rectMin.y},
									fieldShape.rectMax,
									{fieldShape.rectMin.x, fieldShape.rectMax.y}});
		plate.shapes.push_back(std::move(fieldShape));
		stack.plates.push_back(std::move(plate));
	}

	std::vector<int> area(static_cast<size_t>(nLab), 0);
	for (uint8_t v : labels) {
		if (v < nLab) {
			++area[v];
		}
	}

	std::vector<uint8_t> under(static_cast<size_t>(nLab) * static_cast<size_t>(nLab), 0);
	if (s.completeUnder) {
		for (int inner = 0; inner < nLab; ++inner) {
			if (inner == field) {
				continue;
			}
			for (int outer = 0; outer < nLab; ++outer) {
				if (outer == inner || outer == field) {
					continue;
				}
				if (labelEnclosed(labels, img.w, img.h, inner, outer)) {
					under[static_cast<size_t>(outer * nLab + inner)] = 1;
				}
			}
		}
	}
	std::vector<std::vector<uint8_t>> lockedUnder;
	collectLockedUnder(kept, img, labels, nLab, field, lockedUnder);

	std::vector<int> live;
	for (int i = 0; i < nLab; ++i) {
		if (i == field && (s.keepBackground || s.dropBackground)) {
			continue;
		}
		if (area[static_cast<size_t>(i)] < 8) {
			continue;
		}
		if (inkParked(s, colors[static_cast<size_t>(i)])) {
			continue;
		}
		bool keptLocked = false;
		const float lockTol2 = floodLabTol(s.satFloor) * floodLabTol(s.satFloor);
		for (const auto& plate : kept.plates) {
			if (plate.locked && plate.included && !plate.isField &&
				labCloseCol(plate.color, colors[static_cast<size_t>(i)], lockTol2)) {
				keptLocked = true;
				break;
			}
		}
		if (keptLocked) {
			continue;
		}
		live.push_back(i);
	}
	std::sort(live.begin(), live.end(), [&](int a, int b) {
		return area[static_cast<size_t>(a)] > area[static_cast<size_t>(b)];
	});
	tickProgress(progress, "Plates", 0.55f);
	if (cancelled(progress)) {
		return splice();
	}

	int plateDone = 0;
	const int plateWant = static_cast<int>(live.size());

	for (int lab : live) {
		std::vector<uint8_t> fg(static_cast<size_t>(img.w * img.h), 0);
		const std::vector<uint8_t>* tagged = nullptr;
		if (lab < static_cast<int>(lockedUnder.size()) &&
			!lockedUnder[static_cast<size_t>(lab)].empty()) {
			tagged = &lockedUnder[static_cast<size_t>(lab)];
		}
		for (size_t p = 0; p < fg.size(); ++p) {
			const int v = labels[p];
			if (v == lab ||
				(s.completeUnder && v < nLab && under[static_cast<size_t>(lab * nLab + v)] != 0) ||
				(tagged && (*tagged)[p] != 0)) {
				fg[p] = 1;
			}
		}
		TracePlate plate;
		plate.color = colors[static_cast<size_t>(lab)];
		plate.z = z++;
		if (s.hatchAsFill && hatchy(raw, img.w, img.h, lab)) {
			plate.fillStyle = 1;
			dilate(fg, img.w, img.h, 2);
		}
		if (s.selectFitPx != 0) {
			fitMask(fg, img.w, img.h, s.selectFitPx);
		}
		if (s.classifyShapes) {
			auto loops = marchingLoops(fg, img.w, img.h);
			finishPlate(fg, std::move(loops), s, img, plate);
		} else {
			outlinePlatePotrace(fg, s, img, plate);
		}
		if (!plate.empty()) {
			stack.plates.push_back(std::move(plate));
		}
		++plateDone;
		tickProgress(progress, "Plates",
					 0.55f + 0.4f * static_cast<float>(plateDone) /
								 static_cast<float>(std::max(1, plateWant)));
		if (cancelled(progress)) {
			return splice();
		}
	}
	const int n = splice();
	completeOccupiedHoles(stack, s.classifyShapes);
	if (s.classifyShapes) {
		completeSharedBoundaries(stack, s.contactTolMm);
		completeOccupiedHoles(stack, true);
	}
	reassignZ(stack);
	return n;
}

} // namespace

int flattenStack(const TraceStack& stack, ecs::CPaths& out) {
	out.clear();
	for (const auto& plate : stack.plates) {
		if (!plate.included) {
			continue;
		}
		for (const auto& shape : plate.shapes) {
			if (shape.path.empty()) {
				continue;
			}
			const int idx = static_cast<int>(out.paths.size());
			out.paths.push_back(shape.path);
			out.pathFilled.resize(static_cast<size_t>(idx) + 1, shape.stroked ? 0 : 1);
			out.pathStroked.resize(static_cast<size_t>(idx) + 1, shape.stroked ? 1 : 0);
			out.pathColors.resize(static_cast<size_t>(idx) + 1, plate.color);
			out.pathStrokeColors.resize(static_cast<size_t>(idx) + 1, plate.color);
			out.pathStrokeWidths.resize(static_cast<size_t>(idx) + 1,
										shape.stroked ? std::max(0.5f, shape.strokeWidth) : 0.f);
			out.pathFillRule.resize(static_cast<size_t>(idx) + 1, shape.evenOdd);
		}
	}
	return static_cast<int>(out.paths.size());
}

namespace {

ecs::CPath translatePath(const ecs::CPath& src, const glm::vec2& delta) {
	if (delta.x == 0.f && delta.y == 0.f) {
		return src;
	}
	ecs::CPath out = src;
	for (auto& cmd : out.commands) {
		switch (cmd.type) {
		case ecs::CPath::Cmd::MoveTo:
		case ecs::CPath::Cmd::LineTo:
		case ecs::CPath::Cmd::ArcTo:
			cmd.p += delta;
			break;
		case ecs::CPath::Cmd::QuadTo:
			cmd.p += delta;
			cmd.c1 += delta;
			break;
		case ecs::CPath::Cmd::CubicTo:
			cmd.p += delta;
			cmd.c1 += delta;
			cmd.c2 += delta;
			break;
		case ecs::CPath::Cmd::Close:
			break;
		}
	}
	return out;
}

} // namespace

int buildPreviewScene(MEcs& ecs, std::vector<entt::entity>& outLayers, const TraceStack& stack,
					  const glm::vec2& originShift, bool skipField) {
	for (entt::entity e : outLayers) {
		ecs.destroyEntity(e);
	}
	outLayers.clear();
	outLayers.reserve(stack.plates.size());
	for (const auto& plate : stack.plates) {
		if (!plate.included || (skipField && plate.isField)) {
			continue;
		}
		ecs::CPaths bag;
		bag.paths.reserve(plate.shapes.size());
		bag.pathColors.reserve(plate.shapes.size());
		bag.pathFilled.reserve(plate.shapes.size());
		bag.pathStroked.reserve(plate.shapes.size());
		bag.pathStrokeColors.reserve(plate.shapes.size());
		bag.pathStrokeWidths.reserve(plate.shapes.size());
		bag.pathFillRule.reserve(plate.shapes.size());
		for (const auto& shape : plate.shapes) {
			if (shape.path.empty()) {
				continue;
			}
			bag.paths.push_back(translatePath(shape.path, originShift));
			bag.pathColors.push_back(plate.color);
			bag.pathFilled.push_back(shape.stroked ? 0u : 1u);
			bag.pathStroked.push_back(shape.stroked ? 1u : 0u);
			bag.pathStrokeColors.push_back(plate.color);
			bag.pathStrokeWidths.push_back(shape.stroked ? std::max(0.35f, shape.strokeWidth)
														 : 0.f);
			bag.pathFillRule.push_back(shape.evenOdd ? 1u : 0u);
		}
		if (bag.paths.empty()) {
			continue;
		}
		const entt::entity e = ecs.createEntity("trace-plate");
		ecs::CPlotLayer layer;
		layer.visible = true;
		layer.color = plate.color;
		ecs.addComponent<ecs::CPlotLayer>(e, layer);
		ecs.addComponent<ecs::CPaths>(e, std::move(bag));
		outLayers.push_back(e);
	}
	return static_cast<int>(outLayers.size());
}

void fitSelectionMask(std::vector<uint8_t>& fg, int w, int h, int fitPx) {
	fitMask(fg, w, h, fitPx);
}

bool wand(const rig::pixel::Raster& src, const TraceSettings& settings, float seedX, float seedY,
		  float tolerance, TraceShape& outShape, glm::vec4& outColor, float drawX, float drawY,
		  float drawW, float drawH) {
	outShape = {};
	outColor = {0.f, 0.f, 0.f, 1.f};
	if (src.width < 2 || src.height < 2) {
		return false;
	}
	Work img = makeWork(src, drawX, drawY, drawW, drawH, settings.workDim, nullptr);
	if (img.w < 2 || img.h < 2) {
		return false;
	}
	const glm::vec2 seedPx = img.toPx(seedX, seedY);
	const int sx = static_cast<int>(std::round(seedPx.x));
	const int sy = static_cast<int>(std::round(seedPx.y));
	if (sx < 0 || sy < 0 || sx >= img.w || sy >= img.h) {
		return false;
	}

	const uint8_t* seed = img.px(sx, sy);
	const bool clearSeed = seed[3] < 16;
	const float sr = static_cast<float>(seed[0]);
	const float sg = static_cast<float>(seed[1]);
	const float sb = static_cast<float>(seed[2]);
	// 441.68 = max RGB distance (black to white); tolerance scales it.
	const float maxDist = std::clamp(tolerance, 0.f, 1.f) * 441.68f;
	const float maxDist2 = maxDist * maxDist;
	auto matches = [&](const uint8_t* p) {
		if (clearSeed) {
			return p[3] < 16;
		}
		if (p[3] < 16) {
			return false;
		}
		const float dr = static_cast<float>(p[0]) - sr;
		const float dg = static_cast<float>(p[1]) - sg;
		const float db = static_cast<float>(p[2]) - sb;
		return dr * dr + dg * dg + db * db <= maxDist2;
	};

	std::vector<uint8_t> fg(static_cast<size_t>(img.w * img.h), 0);
	std::vector<int> pending;
	pending.push_back(sy * img.w + sx);
	fg[static_cast<size_t>(sy * img.w + sx)] = 1;
	double accR = 0.0;
	double accG = 0.0;
	double accB = 0.0;
	size_t count = 0;
	while (!pending.empty()) {
		const int at = pending.back();
		pending.pop_back();
		const int x = at % img.w;
		const int y = at / img.w;
		const uint8_t* p = img.px(x, y);
		accR += p[0];
		accG += p[1];
		accB += p[2];
		++count;
		const int nbr[4][2] = {{x - 1, y}, {x + 1, y}, {x, y - 1}, {x, y + 1}};
		for (const auto& n : nbr) {
			if (n[0] < 0 || n[1] < 0 || n[0] >= img.w || n[1] >= img.h) {
				continue;
			}
			const int idx = n[1] * img.w + n[0];
			if (fg[static_cast<size_t>(idx)]) {
				continue;
			}
			if (matches(img.px(n[0], n[1]))) {
				fg[static_cast<size_t>(idx)] = 1;
				pending.push_back(idx);
			}
		}
	}

	if (settings.selectFitPx != 0) {
		fitMask(fg, img.w, img.h, settings.selectFitPx);
	}
	TracePlate plate;
	if (settings.classifyShapes) {
		auto loops = marchingLoops(fg, img.w, img.h);
		finishPlate(fg, std::move(loops), settings, img, plate);
	} else {
		outlinePlatePotrace(fg, settings, img, plate);
	}
	if (plate.shapes.empty() || plate.shapes.front().path.empty()) {
		return false;
	}
	// The flood is one island; shapes.front() is the largest if it split.
	outShape = std::move(plate.shapes.front());
	const double n = static_cast<double>(std::max<size_t>(1, count));
	outColor = {static_cast<float>(accR / n / 255.0), static_cast<float>(accG / n / 255.0),
				static_cast<float>(accB / n / 255.0), clearSeed ? 0.f : 1.f};
	return true;
}

int sampleInks(const rig::pixel::Raster& src, const TraceSettings& settings, TraceSample& out,
			   float drawX, float drawY, float drawW, float drawH) {
	out = {};
	if (src.width < 2 || src.height < 2) {
		return 0;
	}
	Work img = makeWork(src, drawX, drawY, drawW, drawH, settings.workDim, nullptr);
	if (img.w < 2 || img.h < 2) {
		return 0;
	}
	if (settings.invert) {
		for (size_t i = 0; i < img.rgba.size(); i += 4) {
			img.rgba[i] = static_cast<uint8_t>(255 - img.rgba[i]);
			img.rgba[i + 1] = static_cast<uint8_t>(255 - img.rgba[i + 1]);
			img.rgba[i + 2] = static_cast<uint8_t>(255 - img.rgba[i + 2]);
		}
	}
	boxBlur(img, std::min(settings.blurRadius, 4.f));
	std::vector<uint8_t> labels;
	std::vector<glm::vec4> colors;
	const int want =
		std::clamp(settings.inkCount > 0 ? settings.inkCount : settings.posterizeLevels, 2, 8);
	if (settings.hueDetect) {
		floodSelectInks(img, want, settings.satFloor, settings.despeckleArea, labels, colors);
	} else {
		kmeansRgb(img, want, labels, colors);
	}
	speckleClean(labels, img.w, img.h);
	maskTransparentLabels(img, labels);
	out.w = img.w;
	out.h = img.h;
	out.drawX = img.drawX;
	out.drawY = img.drawY;
	out.drawW = img.drawW;
	out.drawH = img.drawH;
	out.labels = std::move(labels);
	out.colors = std::move(colors);
	out.included.assign(out.colors.size(), 1);
	return static_cast<int>(out.colors.size());
}

void plannedWorkSize(int srcW, int srcH, int workDim, int& outW, int& outH) {
	srcW = std::max(0, srcW);
	srcH = std::max(0, srcH);
	int step = 1;
	if (workDim > 0) {
		while (srcW / step > workDim || srcH / step > workDim) {
			++step;
		}
	}
	outW = std::max(1, srcW / step);
	outH = std::max(1, srcH / step);
}

int runStack(const rig::pixel::Raster& src, const TraceSettings& settings, TraceStack& out,
			 float drawX, float drawY, float drawW, float drawH, Progress* progress,
			 const TraceStack* reserved) {
	if (progress) {
		progress->setCancelable(true);
		progress->begin("Trace");
		progress->tick("Prepare", 0.01f);
	}
	Work img = makeWork(src, drawX, drawY, drawW, drawH, settings.workDim, progress);
	const int n = runStackWork(std::move(img), settings, out, progress, reserved);
	if (progress) {
		progress->finish(cancelled(progress) ? "Cancelled" : (n > 0 ? "Done" : "No plates"));
	}
	return n;
}

int run(const rig::pixel::Raster& src, const TraceSettings& settings, ecs::CPaths& out, float drawX,
		float drawY, float drawW, float drawH, Progress* progress) {
	TraceStack stack;
	runStack(src, settings, stack, drawX, drawY, drawW, drawH, progress);
	return flattenStack(stack, out);
}

int runGrey(const ecs::CWorkingRaster& src, const TraceSettings& settings, ecs::CPaths& out,
			Progress* progress) {
	rig::pixel::Raster rgba;
	rgba.width = src.w;
	rgba.height = src.h;
	rgba.rgba.assign(static_cast<size_t>(std::max(0, src.w * src.h) * 4), 255);
	if (!src.empty()) {
		for (int i = 0; i < src.w * src.h; ++i) {
			const uint8_t y = src.grey[static_cast<size_t>(i)];
			uint8_t* p = rgba.rgba.data() + static_cast<size_t>(i * 4);
			p[0] = y;
			p[1] = y;
			p[2] = y;
			p[3] = 255;
		}
	}
	TraceSettings s = settings;
	s.hueDetect = false;
	return run(rgba, s, out, src.drawX, src.drawY, src.drawW, src.drawH, progress);
}

const char* shapeKindName(ShapeKind kind) {
	switch (kind) {
	case ShapeKind::Line:
		return "Line";
	case ShapeKind::Rect:
		return "Rect";
	case ShapeKind::Ellipse:
		return "Ellipse";
	case ShapeKind::Polygon:
		return "Polygon";
	case ShapeKind::Star:
		return "Star";
	case ShapeKind::Arc:
		return "Arc";
	case ShapeKind::Ring:
		return "Ring";
	case ShapeKind::Capsule:
		return "Capsule";
	case ShapeKind::Stroke:
		return "Stroke";
	case ShapeKind::Path:
		return "Path";
	}
	return "Path";
}

const char* polyFamilyName(PolyFamily family) {
	switch (family) {
	case PolyFamily::Regular:
		return "Regular";
	case PolyFamily::Triangle:
		return "Triangle";
	case PolyFamily::RightTriangle:
		return "Right triangle";
	case PolyFamily::Rhombus:
		return "Rhombus";
	case PolyFamily::Parallelogram:
		return "Parallelogram";
	case PolyFamily::Trapezium:
		return "Trapezium";
	case PolyFamily::Kite:
		return "Kite";
	}
	return "Regular";
}

std::string plateInkName(const TracePlate& plate) {
	if (plate.isField) {
		return "Field";
	}
	const float r = plate.color.r;
	const float g = plate.color.g;
	const float b = plate.color.b;
	const float mx = std::max(r, std::max(g, b));
	const float mn = std::min(r, std::min(g, b));
	const float sat = (mx <= 1e-6f) ? 0.f : (mx - mn) / mx;
	if (mx < 0.14f) {
		return "Black";
	}
	if (sat < 0.12f && mx > 0.88f) {
		return "White";
	}
	if (sat < 0.12f) {
		return "Grey";
	}
	const float d = mx - mn;
	float h = 0.f;
	if (mx == r) {
		h = std::fmod((g - b) / d, 6.f);
	} else if (mx == g) {
		h = (b - r) / d + 2.f;
	} else {
		h = (r - g) / d + 4.f;
	}
	h *= 60.f;
	if (h < 0.f) {
		h += 360.f;
	}
	if (h < 30.f || h >= 330.f) {
		return "Red";
	}
	if (h < 75.f) {
		return "Yellow";
	}
	if (h < 160.f) {
		return "Green";
	}
	if (h < 200.f) {
		return "Cyan";
	}
	if (h < 270.f) {
		return "Blue";
	}
	return "Magenta";
}

int hitPlate(const TraceStack& stack, float x, float y) {
	const glm::vec2 q{x, y};
	for (int i = static_cast<int>(stack.plates.size()) - 1; i >= 0; --i) {
		const auto& plate = stack.plates[static_cast<size_t>(i)];
		if (!plate.included || plate.empty()) {
			continue;
		}
		if (plateContainsMm(plate, q)) {
			return i;
		}
	}
	return -1;
}

int hitShape(const TracePlate& plate, float x, float y) {
	if (!plate.included) {
		return -1;
	}
	const glm::vec2 q{x, y};
	for (int i = static_cast<int>(plate.shapes.size()) - 1; i >= 0; --i) {
		if (shapeContainsMm(plate.shapes[static_cast<size_t>(i)], q)) {
			return i;
		}
	}
	return -1;
}

bool applyShapeKind(TraceStack& stack, int plate, int shape, ShapeKind kind, float cornerRadius,
					bool square, float contactTolMm) {
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return false;
	}
	TracePlate& ink = stack.plates[static_cast<size_t>(plate)];
	if (ink.isField || shape < 0 || shape >= static_cast<int>(ink.shapes.size())) {
		return false;
	}
	TraceShape& mark = ink.shapes[static_cast<size_t>(shape)];
	const auto contours = shapeContours(mark);
	std::vector<glm::vec2> pts;
	std::vector<glm::vec2> covered;
	if (kind == ShapeKind::Ellipse || kind == ShapeKind::Stroke || kind == ShapeKind::Line ||
		kind == ShapeKind::Ring) {
		if (!contours.empty()) {
			pts = contours.front();
		}
	} else {
		collectFitPoints(stack, plate, shape, pts, covered, contactTolMm);
		if (pts.empty()) {
			for (const auto& c : contours) {
				pts.insert(pts.end(), c.begin(), c.end());
			}
		}
	}
	if (kind != ShapeKind::Path && kind != ShapeKind::Stroke && kind != ShapeKind::Line &&
		pts.size() < 3) {
		return false;
	}

	if (kind == ShapeKind::Ellipse) {
		if (contours.size() >= 2 && applyCircularStrokeMm(mark, contours[0], contours[1])) {
			ink.locked = true;
			retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
			reassignZ(stack);
			return true;
		}
		glm::vec2 c = mark.center;
		float rx = mark.radius;
		float ry = mark.radius2 > 0.f ? mark.radius2 : mark.radius;
		if (rx < 0.1f || ry < 0.1f) {
			float ang = 0.f;
			glm::vec2 mn{};
			glm::vec2 mx{};
			if (minObb(pts, ang, mn, mx) && (mx.x - mn.x) > 1.f && (mx.y - mn.y) > 1.f) {
				const float cx = 0.5f * (mn.x + mx.x);
				const float cy = 0.5f * (mn.y + mx.y);
				const float ics = std::cos(ang);
				const float isn = std::sin(ang);
				c = {cx * ics - cy * isn, cx * isn + cy * ics};
				rx = 0.5f * (mx.x - mn.x);
				ry = 0.5f * (mx.y - mn.y);
				mark.rotation = glm::degrees(ang);
			} else if (!fitCircleLoop(pts, c, rx)) {
				return false;
			} else {
				ry = rx;
			}
		}
		mark.kind = ShapeKind::Ellipse;
		mark.center = c;
		mark.radius = rx;
		mark.radius2 = ry;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = ellipsePathMm(c, rx, ry);
	} else if (kind == ShapeKind::Rect) {
		glm::vec2 mn = pts.front();
		glm::vec2 mx = pts.front();
		for (const auto& p : pts) {
			mn = glm::min(mn, p);
			mx = glm::max(mx, p);
		}
		if (square) {
			squareBounds(mn, mx);
		}
		mark.kind = ShapeKind::Rect;
		mark.rectMin = mn;
		mark.rectMax = mx;
		mark.stroked = 0;
		mark.evenOdd = 0;
		float r = cornerRadius;
		if (r < 0.f) {
			r = estimateCornerRadius(pts, mn, mx, &covered);
		}
		if (r < 0.04f * std::min(mx.x - mn.x, mx.y - mn.y)) {
			r = 0.f;
		}
		mark.cornerRadius = std::clamp(r, 0.f, 0.5f * std::min(mx.x - mn.x, mx.y - mn.y));
		mark.path = roundRectPathMm(mn, mx, mark.cornerRadius);
	} else if (kind == ShapeKind::Line) {
		if (pts.size() < 2) {
			return false;
		}
		glm::vec2 mn = pts.front();
		glm::vec2 mx = pts.front();
		for (const auto& p : pts) {
			mn = glm::min(mn, p);
			mx = glm::max(mx, p);
		}
		const glm::vec2 span = mx - mn;
		const bool horiz = span.x >= span.y;
		const glm::vec2 a =
			horiz ? glm::vec2{mn.x, 0.5f * (mn.y + mx.y)} : glm::vec2{0.5f * (mn.x + mx.x), mn.y};
		const glm::vec2 b =
			horiz ? glm::vec2{mx.x, 0.5f * (mn.y + mx.y)} : glm::vec2{0.5f * (mn.x + mx.x), mx.y};
		mark.kind = ShapeKind::Line;
		mark.stroked = 1;
		mark.evenOdd = 0;
		mark.rectMin = a;
		mark.rectMax = b;
		mark.center = 0.5f * (a + b);
		mark.strokeWidth = std::max(0.5f, horiz ? span.y : span.x);
		mark.path = linePathMm(a, b);
	} else if (kind == ShapeKind::Polygon) {
		glm::vec2 c;
		float r = 0.f;
		if (!fitCircleLoop(pts, c, r)) {
			return false;
		}
		const int n = mark.sides >= 3 ? mark.sides : 3;
		mark.kind = ShapeKind::Polygon;
		if (mark.family == PolyFamily::Regular && n == 3) {
			mark.family = PolyFamily::Triangle;
		}
		mark.sides = n;
		mark.center = c;
		mark.radius = r;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = regularPolyPathMm(c, r, n, mark.rotation);
	} else if (kind == ShapeKind::Star) {
		glm::vec2 c;
		float r = 0.f;
		if (!fitCircleLoop(pts, c, r)) {
			return false;
		}
		mark.kind = ShapeKind::Star;
		mark.center = c;
		mark.radius = r;
		mark.radius2 = mark.radius2 > 0.f ? mark.radius2 : r * 0.45f;
		mark.sides = mark.sides >= 3 ? mark.sides : 5;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = starPathMm(c, mark.radius, mark.radius2, mark.sides, mark.rotation);
	} else if (kind == ShapeKind::Arc) {
		glm::vec2 c;
		float r = 0.f;
		if (!fitCircleLoop(pts, c, r)) {
			return false;
		}
		mark.kind = ShapeKind::Arc;
		mark.center = c;
		mark.radius = r;
		mark.radius2 = r;
		if (std::abs(mark.endDeg - mark.startDeg) < 1.f) {
			mark.startDeg = 0.f;
			mark.endDeg = 180.f;
		}
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = arcPathMm(c, r, r, mark.startDeg, mark.endDeg, mark.pie != 0);
	} else if (kind == ShapeKind::Ring) {
		if (contours.size() < 2) {
			return false;
		}
		if (applyCircularStrokeMm(mark, contours[0], contours[1])) {
			ink.locked = true;
			retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
			reassignZ(stack);
			return true;
		}
		glm::vec2 c;
		glm::vec2 ch;
		float R = 0.f;
		float r = 0.f;
		if (!fitCircleLoop(contours[0], c, R) || !fitCircleLoop(contours[1], ch, r) || R <= r) {
			return false;
		}
		mark.kind = ShapeKind::Ring;
		mark.center = c;
		mark.radius = R;
		mark.radius2 = r;
		mark.stroked = 0;
		mark.evenOdd = 1;
		mark.path = ringPathMm(c, R, r);
	} else if (kind == ShapeKind::Capsule) {
		float ang = 0.f;
		glm::vec2 mn;
		glm::vec2 mx;
		if (!minObb(pts, ang, mn, mx)) {
			return false;
		}
		const float w = mx.x - mn.x;
		const float h = mx.y - mn.y;
		if (w < 1e-3f || h < 1e-3f) {
			return false;
		}
		const float cx = 0.5f * (mn.x + mx.x);
		const float cy = 0.5f * (mn.y + mx.y);
		const float ics = std::cos(ang);
		const float isn = std::sin(ang);
		const glm::vec2 mid{cx * ics - cy * isn, cx * isn + cy * ics};
		const float longHalf = 0.5f * std::max(w, h);
		const float rad = 0.5f * std::min(w, h);
		const float along = std::max(0.f, longHalf - rad);
		const float axis = (w >= h) ? ang : ang + glm::radians(90.f);
		mark.kind = ShapeKind::Capsule;
		mark.center = mid;
		mark.radius = rad;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = stadiumPathMm(mid, along, rad, axis);
	} else if (kind == ShapeKind::Stroke) {
		if (contours.size() >= 2 && applyCircularStrokeMm(mark, contours[0], contours[1])) {
			ink.locked = true;
			retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
			reassignZ(stack);
			return true;
		}
		mark.kind = ShapeKind::Stroke;
		mark.stroked = 1;
		if (mark.strokeWidth <= 0.f) {
			const float area = contours.empty() ? 0.f : shoelace(contours.front());
			const float peri = contours.empty() ? 0.f : perimeter(contours.front());
			mark.strokeWidth = peri > 1.f ? std::max(0.5f, 2.f * area / peri) : 1.f;
		}
	} else {
		mark.kind = ShapeKind::Path;
		mark.stroked = 0;
		if (!potraceExistingShape(mark) && !contours.empty()) {
			bool hasCubic = false;
			for (const auto& cmd : mark.path.commands) {
				if (cmd.type == ecs::CPath::Cmd::CubicTo) {
					hasCubic = true;
					break;
				}
			}
			if (!hasCubic) {
				ecs::CPath fitted = pathEdit::fitRingsToPath(contours, 0.8f);
				if (!fitted.empty()) {
					mark.path = std::move(fitted);
				}
			}
		}
	}
	ink.locked = true;
	retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
	reassignZ(stack);
	return true;
}

bool setShapeCornerRadius(TraceStack& stack, int plate, int shape, float radius,
						  float contactTolMm) {
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return false;
	}
	TracePlate& ink = stack.plates[static_cast<size_t>(plate)];
	if (shape < 0 || shape >= static_cast<int>(ink.shapes.size())) {
		return false;
	}
	TraceShape& mark = ink.shapes[static_cast<size_t>(shape)];
	if (mark.kind != ShapeKind::Rect) {
		return applyShapeKind(stack, plate, shape, ShapeKind::Rect, radius, false, contactTolMm);
	}
	const glm::vec2 mn = glm::min(mark.rectMin, mark.rectMax);
	const glm::vec2 mx = glm::max(mark.rectMin, mark.rectMax);
	mark.cornerRadius = std::clamp(radius, 0.f, 0.5f * std::min(mx.x - mn.x, mx.y - mn.y));
	mark.path = roundRectPathMm(mn, mx, mark.cornerRadius);
	ink.locked = true;
	retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
	return true;
}

bool expandShape(TraceStack& stack, int plate, int shape, float contactTolMm) {
	if (plate < 0 || plate >= static_cast<int>(stack.plates.size())) {
		return false;
	}
	TracePlate& ink = stack.plates[static_cast<size_t>(plate)];
	if (shape < 0 || shape >= static_cast<int>(ink.shapes.size())) {
		return false;
	}
	TraceShape& mark = ink.shapes[static_cast<size_t>(shape)];
	if (mark.kind == ShapeKind::Line) {
		glm::vec2 a = mark.rectMin;
		glm::vec2 b = mark.rectMax;
		if (glm::length(b - a) < 1e-4f) {
			a = {mark.center.x - 0.5f, mark.center.y};
			b = {mark.center.x + 0.5f, mark.center.y};
		}
		const glm::vec2 ab = b - a;
		glm::vec2 tang = glm::dot(ab, ab) > 1e-8f ? glm::normalize(ab) : glm::vec2{1.f, 0.f};
		const glm::vec2 n{-tang.y, tang.x};
		const float half = std::max(0.25f, mark.strokeWidth * 0.5f);
		const glm::vec2 p0 = a + n * half;
		const glm::vec2 p1 = b + n * half;
		const glm::vec2 p2 = b - n * half;
		const glm::vec2 p3 = a - n * half;
		mark.kind = ShapeKind::Rect;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.cornerRadius = 0.f;
		mark.rectMin = glm::min(glm::min(p0, p1), glm::min(p2, p3));
		mark.rectMax = glm::max(glm::max(p0, p1), glm::max(p2, p3));
		mark.path = polyPath({p0, p1, p2, p3});
		ink.locked = true;
		retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
		reassignZ(stack);
		return true;
	}
	if (mark.kind == ShapeKind::Stroke) {
		ecs::CPath band = offsetBandPath(mark.path, std::max(0.25f, mark.strokeWidth * 0.5f));
		if (band.empty()) {
			return false;
		}
		mark.kind = ShapeKind::Path;
		mark.stroked = 0;
		mark.evenOdd = 0;
		mark.path = std::move(band);
		ink.locked = true;
		retargetCutsWithPrimitive(stack, plate, shape, contactTolMm);
		reassignZ(stack);
		return true;
	}
	return false;
}

} // namespace trace
} // namespace rigkit
