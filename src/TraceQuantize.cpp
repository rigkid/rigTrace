#include "Trace.h"
#include "TraceInternal.h"

#include "core/util/Progress.h"

#include <glm/glm.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <unordered_map>
#include <vector>

namespace rigkit {
namespace trace {
namespace {

bool cancelled(Progress* progress) {
	return progress && progress->cancelRequested();
}

void tickProgress(Progress* progress, const char* label, float t) {
	if (progress) {
		progress->tick(label, t);
	}
}

struct Cluster {
	float r = 0.f, g = 0.f, b = 0.f;
	int n = 0;
};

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

} // namespace

namespace detail {

Work makeWork(const rigkit::pixel::Raster& src, float drawX, float drawY, float drawW, float drawH,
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

float floodLabTol(float satFloor) {
	return 8.f + std::clamp(satFloor, 0.f, 0.6f) * 40.f;
}

bool labCloseCol(const glm::vec4& a, const glm::vec4& b, float tol2) {
	const glm::vec3 d = rgbToLab(a.r, a.g, a.b) - rgbToLab(b.r, b.g, b.b);
	return glm::dot(d, d) <= tol2;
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

} // namespace detail

int sampleInks(const rigkit::pixel::Raster& src, const TraceSettings& settings, TraceSample& out,
			   float drawX, float drawY, float drawW, float drawH) {
	out = {};
	if (src.width < 2 || src.height < 2) {
		return 0;
	}
	detail::Work img = detail::makeWork(src, drawX, drawY, drawW, drawH, settings.workDim, nullptr);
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
	detail::boxBlur(img, std::min(settings.blurRadius, 4.f));
	std::vector<uint8_t> labels;
	std::vector<glm::vec4> colors;
	const int want =
		std::clamp(settings.inkCount > 0 ? settings.inkCount : settings.posterizeLevels, 2, 8);
	if (settings.hueDetect) {
		detail::floodSelectInks(img, want, settings.satFloor, settings.despeckleArea, labels,
								colors);
	} else {
		detail::kmeansRgb(img, want, labels, colors);
	}
	detail::speckleClean(labels, img.w, img.h);
	detail::maskTransparentLabels(img, labels);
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

} // namespace trace
} // namespace rigkit
