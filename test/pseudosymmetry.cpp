// Check that pseudosymmetric rotations are found, completed and used by both search paths.
#include "portability/runtime.hpp"
#include "idx/indexer.hpp"
#include "idx/pseudosymmetry.hpp"
#include "idx/search_sampling.hpp"
#include "modality/ebsd/idx.hpp"
#include "modality/ebsd/pseudosymmetry.hpp"

#include <iostream>
#include <random>

using Quat = xtal::Quat<double>;
using Complex = std::complex<double>;
using emsphinx::BackProjector;
using emsphinx::ImageProcessor;
using emsphinx::Indexer;
using emsphinx::MasterSpectra;
using emsphinx::Result;
using emsphinx::findPseudosymmetry;
using emsphinx::pseudosymmetryVariants;
namespace sphere = emsphinx::sphere;
namespace square = emsphinx::square;

namespace {

void require(bool condition, const char* message) {
	if(!condition) throw std::runtime_error(message);
}

const double root = std::sqrt(0.5);
const Quat cube(0.5, 0.5, 0.5, 0.5);//120 degrees about [111]

void testWarning(const std::string& file) {
	using emsphinx::ebsd::pseudosymmetryWarning;
	using emsphinx::ebsd::symmetryWarnings;
	emsphinx::ebsd::Namelist nml;
	nml.masterFiles = {"input/crystal.sht"};
	std::vector<MasterSpectra<double>> phases;
	phases.emplace_back(file);
	auto phase = phases.front().phase();
	phase.name.clear();
	phases.front().setPhase(phase);
	using Risks = emsphinx::SymmetryRisks<double>;
	const Risks none, one{{{0.7, cube}}, {}}, several{{{0.95, Quat(std::sqrt(0.75), 0, 0, 0.5)}, {0.7, Quat(0, 0, 1, 0)}}, {}};
	require(pseudosymmetryWarning(nml, phases, {}).empty(), "warned with psymfile set");
	require(pseudosymmetryWarning(nml, phases, {none}).empty(), "warned without a pseudosymmetry");
	const std::string warning =
		"pseudosymmetry warning: crystal.sht has a pseudosymmetric rotation of 120 degrees about [1, 1, 1] (Cartesian).\n"
		"Normalized autocorrelation: 0.70 (warning threshold: 0.70). Patterns may be misindexed by this rotation.\n";
	const std::string block = warning +
		"\nTo test pseudosymmetric orientations during indexing, save the following as pseudosymmetry.txt:\n"
		"qu\n1\n0.500000 0.500000 0.500000 0.500000\n\n";
	require(pseudosymmetryWarning(nml, phases, {one}, "dir\\scan.nml") ==
	        block + "and set in scan.nml:\n psymfile = 'pseudosymmetry.txt',\n\n", "command line warning changed");
	require(pseudosymmetryWarning(nml, phases, {one}) ==
	        block + "and select it as psymfile under Input Files.\n\n", "wrong desktop instructions");
	emsphinx::SearchSampling faulty;
	faulty.rejected = 16;
	faulty.similarity = 0.8;
	const std::string missing =
		" doesn't have 16 of the 24 rotations of its point group m3m (lowest normalized autocorrelation: 0.80, "
		"expected at least 0.95). The master pattern may be faulty, which can shift the orientations.\n";
	const auto master = "warning: crystal.sht" + missing;
	require(symmetryWarnings(nml, phases, {{}}, {none}).empty(), "warned about a symmetric master");
	require(symmetryWarnings(nml, phases, {faulty}, {}) == master, "psymfile hid a faulty master");
	for(const std::string settings : {"", "scan.nml"}) {
		require(symmetryWarnings(nml, phases, {faulty}, {one}, settings) ==
		        master + "\n" + pseudosymmetryWarning(nml, phases, {one}, settings), "lost a symmetry warning");
	}
	require(pseudosymmetryWarning(nml, phases, {several}, "scan.nml") ==
		"pseudosymmetry warning: crystal.sht has 2 pseudosymmetric rotations (Cartesian):\n"
		"  60 degrees about [0, 0, 1], normalized autocorrelation: 0.95\n"
		"  180 degrees about [0, 1, 0], normalized autocorrelation: 0.70\n"
		"Warning threshold: 0.70. Patterns may be misindexed by these rotations.\n"
		"\nTo test pseudosymmetric orientations during indexing, save the following as pseudosymmetry.txt:\n"
		"qu\n2\n0.866025 0.000000 0.000000 0.500000\n0.000000 0.000000 1.000000 0.000000\n\n"
		"and set in scan.nml:\n psymfile = 'pseudosymmetry.txt',\n\n", "wrong warning for several rotations");

	auto setGroup = [&](const char* group) {
		phase.pg = xtal::PointGroup(group);
		phases.front().setPhase(phase);
	};
	setGroup("6mm");
	const Quat half(0, 1, 0, 0), quarter(root, 0, 0, root);
	require(pseudosymmetryWarning(nml, phases, {Risks{{}, {0.699, half}}}).empty(), "warned about clearly different polarities");
	const std::string polar =
		"polarity warning: crystal.sht has two polarities, related by a rotation of 180 degrees about [1, 0, 0] (Cartesian).\n"
		"Normalized autocorrelation: 0.93 (warning threshold: 0.70). Patterns may be indexed with the wrong polarity.\n";
	const Risks reversed{{}, {0.93, half}};
	require(pseudosymmetryWarning(nml, phases, {reversed}, "scan.nml") == polar +
		"\nTo test both polarities during indexing, save the following as pseudosymmetry.txt:\n"
		"qu\n1\n0.000000 1.000000 0.000000 0.000000\n\n"
		"and set in scan.nml:\n psymfile = 'pseudosymmetry.txt',\n\n", "wrong polarity warning");
	require(pseudosymmetryWarning(nml, phases, {Risks{{}, {0.9991, half}}}, "scan.nml") ==
		"polarity warning: crystal.sht has two polarities, related by a rotation of 180 degrees about [1, 0, 0] (Cartesian).\n"
		"Normalized autocorrelation: 0.999 (warning threshold: 0.70). They are nearly indistinguishable, so don't rely on the indexed polarity.\n\n",
		"offered to test polarities that can't be distinguished");
	setGroup("-42m");
	require(pseudosymmetryWarning(nml, phases, {Risks{{{0.7, cube}}, {0.96, quarter}}}, "scan.nml") ==
		block + "and set in scan.nml:\n psymfile = 'pseudosymmetry.txt',\n\n"
		"polarity warning: crystal.sht has two polarities, related by a rotation of 90 degrees about [0, 0, 1] (Cartesian).\n"
		"Normalized autocorrelation: 0.96 (warning threshold: 0.70). Patterns may be indexed with the wrong polarity.\n"
		"\nTo test both polarities as well, save the following as pseudosymmetry.txt instead:\n"
		"qu\n4\n0.500000 0.500000 0.500000 0.500000\n0.707107 0.000000 0.000000 0.707107\n"
		"0.707107 0.000000 0.707107 0.000000\n0.707107 0.707107 0.000000 0.000000\n\n"
		"and set in scan.nml:\n psymfile = 'pseudosymmetry.txt',\n\n", "wrong warning for pseudosymmetry and polarity");
	nml.masterFiles.push_back("input\\second.sht");
	phases.emplace_back(file);
	require(symmetryWarnings(nml, phases, {{}, faulty}, {none, none}) == "warning: second.sht" + missing,
	        "reported the wrong master in a multi-phase scan");
	require(pseudosymmetryWarning(nml, phases, {one, none}) ==
	        warning + "Pseudosymmetric orientations can only be tested in single-phase scans (psymfile).\n\n",
	        "offered a rotation file in a multi-phase scan with one warning");
	require(pseudosymmetryWarning(nml, phases, {reversed, none}) ==
	        polar + "Both polarities can only be tested in single-phase scans (psymfile).\n\n",
	        "offered a polarity file in a multi-phase scan");
}

double nearest(const Quat& q, const xtal::PointGroup& group) {
	return emsphinx::detail::nearestTurn(q, reinterpret_cast<const Quat*>(group.rotOps<double>()), group.numRotOps());
}

void testDistinctRanks() {
	struct Ranking : Indexer<double> { using Indexer<double>::insertVariant; };
	const xtal::PointGroup group("4/mmm");
	const Quat first = Quat(1, 2, 3, 4).normalize();
	const Quat second = first * cube;
	const Quat equivalent = second * Quat(root, 0, 0, root);
	Result<double> ranks[3];
	std::fill_n(ranks, 3, Result<double>{0, 0, -1, {}});
	auto add = [&](const Quat& q, double score) {
		Result<double> match{score, 0, 0, {}};
		xtal::qu2zyz(q.data(), match.qu);
		Ranking::insertVariant(ranks, 3, match, group, 0.016);
	};
	add(first, 0.8);
	add(second, 0.7);
	add(-equivalent, 0.6);
	require(ranks[1].corr == 0.7 && ranks[2].phase == -1, "kept a lower-scoring equivalent");
	add(first * cube.conj(), 0.5);
	add(equivalent, 0.9);
	require(ranks[0].corr == 0.9 && ranks[1].corr == 0.8 && ranks[2].corr == 0.5, "replacing a duplicate displaced a distinct match");
	add(first * Quat(std::cos(0.001), 0, 0, std::sin(0.001)), 0.9);
	require(ranks[1].corr == 0.9, "lost a real tie between distinct orientations");
}

void testVariants() {
	auto count = [](const char* group, const Quat& turn) {
		return pseudosymmetryVariants(std::vector<Quat>{turn}, xtal::PointGroup(group)).size();
	};
	require(count("4/mmm", cube) == 2, "a tetragonal crystal has two cubic pseudosymmetries");
	require(count("-42m", cube) == 2, "wrong rotations without inversion symmetry");
	require(count("mmm", Quat(std::sqrt(0.75), 0, 0, 0.5)) == 2, "60 and -60 degrees are different here");
	require(count("-3m1", Quat(std::sqrt(0.75), 0, 0, 0.5)) == 1, "60 and -60 degrees are equivalent here");
	require(count("m3m", cube) == 0 && count("m3m", Quat(1, 0, 0, 0)) == 0, "kept a symmetry of the crystal");

	// The direction, sign, length and choice of equivalent turn must not matter.
	const xtal::PointGroup group("4/mmm");
	const auto expected = pseudosymmetryVariants(std::vector<Quat>{cube}, group);
	for(const Quat& q : {cube.conj(), -cube, cube * 3.0, Quat(root, 0, 0, root) * cube, Quat(root, root, 0, 0)}) {
		const auto found = pseudosymmetryVariants(std::vector<Quat>{q, cube}, group);
		require(found.size() == expected.size(), "equivalent turns were counted twice");
		const auto alone = pseudosymmetryVariants(std::vector<Quat>{q}, group);
		require(alone.size() == expected.size(), "an equivalent turn gave other rotations");
		for(const Quat& v : expected) {
			require(std::any_of(alone.begin(), alone.end(), [&](const Quat& k) { return nearest(k.conj() * v, group) < 0.01; }),
			        "an equivalent turn missed a rotation");
		}
	}
	bool failed = false;
	try { pseudosymmetryVariants(std::vector<Quat>{Quat(0, 0, 0, 0)}, group); } catch(const std::runtime_error&) { failed = true; }
	require(failed, "accepted an empty rotation");
}

// Nickel with a slight tetragonal or orthorhombic distortion. Its cubic rotations become pseudosymmetric.
MasterSpectra<double> distortedNickel(const std::string& file, uint16_t bw, double strength, const char* group = "4/mmm") {
	MasterSpectra<double> master(file);
	master.resize(bw);
	master.removeDC();
	auto phase = master.phase();
	phase.pg = xtal::PointGroup(group);
	master.setPhase(phase);
	double power = 0;
	for(size_t i = 0; i < size_t(bw) * bw; ++i) power += std::norm(master.data()[i]);
	master.data()[2] += strength * std::sqrt(power);//l = 2, m = 0: no cubic pattern has this term
	return master;
}

void testSimilarity(const std::string& file) {
	require(findPseudosymmetry(MasterSpectra<double>(file), 0.3).empty(), "nickel has no strong pseudosymmetry");
	const auto exact = findPseudosymmetry(distortedNickel(file, 88, 0));
	const auto distorted = findPseudosymmetry(distortedNickel(file, 88, 0.3));
	for(const auto& found : {exact, distorted}) {
		require(found.size() == 1, "missed or repeated the cubic pseudosymmetry");
		// 90 degrees about [100], equivalent to 120 degrees about [111].
		require(nearest(found[0].turn * Quat(root, -root, 0, 0), xtal::PointGroup("1")) < 0.5, "didn't choose the simplest equivalent rotation");
	}
	require(exact[0].similarity > 0.98 && exact[0].similarity <= 1.0001, "wrong similarity for an exact symmetry");
	require(distorted[0].similarity < exact[0].similarity - 0.02, "similarity ignored a distortion");
	require(findPseudosymmetry(distortedNickel(file, 88, 0.3), distorted[0].similarity + 0.001).empty(), "reported a similarity below the minimum");

	// An orthorhombic crystal has four: 90 degrees about each axis and 120 degrees about [111].
	const xtal::PointGroup orthorhombic("mmm");
	const auto several = findPseudosymmetry(distortedNickel(file, 88, 0.1, "mmm"));
	require(several.size() == 4, "missed or repeated a pseudosymmetric rotation");
	std::vector<Quat> turns;
	for(size_t i = 0; i < several.size(); ++i) {
		require(i == 0 || several[i].similarity <= several[i-1].similarity, "rotations are out of order");
		turns.push_back(several[i].turn);
	}
	for(const Quat& q : {cube, Quat(root, root, 0, 0), Quat(root, 0, root, 0), Quat(root, 0, 0, root)}) {
		require(std::any_of(turns.begin(), turns.end(), [&](const Quat& t) { return nearest(t * q.conj(), xtal::PointGroup("1")) < 1; }),
		        "didn't find every cubic rotation");
	}
	require(pseudosymmetryVariants(turns, orthorhombic).size() == 5, "the rotations don't reach every pseudosymmetric orientation");

	// Polar directions are swapped by the Laue class, which must not count.
	auto master = distortedNickel(file, 88, 0.3);
	auto phase = master.phase();
	phase.pg = xtal::PointGroup("4mm");
	master.setPhase(phase);
	const auto polar = findPseudosymmetry(master);
	require(polar.size() == 1 && nearest(polar[0].turn, xtal::PointGroup("4/mmm")) > 45, "reported a polar pseudosymmetry");
}

void testSearchSampling(const std::string& file) {
	auto expect = [](const char* name, size_t side, size_t offsets, size_t irregular) {
		const xtal::PointGroup group(name);
		const auto* ops = reinterpret_cast<const Quat*>(group.rotOps<double>());
		const auto s = emsphinx::searchSampling(side, std::vector<Quat>(ops, ops + group.numRotOps()));
		if(s.offsets == offsets && s.irregular == irregular) return;
		throw std::runtime_error(std::string("wrong search sampling for ") + name + " and a side of " + std::to_string(side) + ": " +
		                         std::to_string(s.offsets) + " positions and " + std::to_string(s.irregular) + " irregular copies");
	};
	// A 6-fold axis shifts alpha by side / 6 steps. For odd sides, the 2-fold
	// axes perpendicular to it add half steps in all three angles.
	const std::pair<size_t, size_t> hexagonal[] = {{225, 4}, {240, 1}, {245, 12}, {250, 3}, {252, 1}, {256, 3}};
	for(const auto& [side, offsets] : hexagonal) expect("6/mmm", side, offsets, 0);
	// Only the 422 rotations of a cubic crystal map the grid onto shifted copies of itself.
	expect("m3m", 225, 8, 16);
	expect("m3m", 240, 1, 16);
	expect("1", 225, 1, 0);

	const auto nickel = emsphinx::searchSampling(225, MasterSpectra<double>(file));
	require(nickel.rejected == 0 && nickel.offsets == 8 && nickel.similarity > 0.99, "rejected a rotation of nickel");
	require(std::abs(nickel.step - 1.6) < 1e-9 && std::abs(nickel.equivalent() - 0.8) < 1e-9, "wrong equivalent spacing");
	auto master = distortedNickel(file, 88, 0.6, "m3m");
	master.data()[0] = 100;//the average brightness says nothing about the symmetry
	const auto faulty = emsphinx::searchSampling(225, master);
	require(faulty.rejected == 16 && faulty.offsets == 8 && faulty.irregular == 0, "accepted rotations that the master doesn't have");
	require(faulty.similarity < emsphinx::symmetryThreshold, "wrong similarity for a faulty master");
}

void testPolarity(const std::string& file) {
	// A cubic crystal without inversion symmetry can have this term (xyz). It changes sign with the polarity.
	auto master = distortedNickel(file, 88, 0, "-43m");
	double power = 0;
	for(size_t i = 0; i < size_t(88) * 88; ++i) power += (i < 88 ? 1 : 2) * std::norm(master.data()[i]);
	master.data()[2 * 88 + 3] += Complex(0, 0.2 * std::sqrt(power));
	const double term = 2 * 0.2 * 0.2;
	const auto found = emsphinx::findPolarity(master);
	require(std::abs(found.similarity - (1 - term) / (1 + term)) < 1e-6, "wrong similarity of the polarities");
	require(nearest(found.turn * Quat(root, 0, 0, -root), xtal::PointGroup("1")) < 0.01, "wrong polarity rotation");
	require(findPseudosymmetry(master).empty(), "reported the polarity as a pseudosymmetry");

	for(const char* name : {"1", "-1", "2", "m", "2/m", "222", "mm2", "mmm", "4", "-4", "4/m", "422", "4mm", "-42m", "-4m2", "4/mmm", "3", "-3", "32",
	                        "3m", "-3m", "6", "-6", "6/m", "622", "6mm", "-6m2", "-62m", "6/mmm", "23", "m3", "432", "-43m", "m3m"}) {
		const xtal::PointGroup group(name);
		auto phase = master.phase();
		phase.pg = group;
		auto crystal = distortedNickel(file, 20, 0);
		crystal.setPhase(phase);
		const auto polarity = emsphinx::findPolarity(crystal);
		const bool polar = group.numRotOps() != group.laueGroup().numRotOps();
		require((nearest(polarity.turn, xtal::PointGroup("1")) > 1) == polar, "wrong set of crystals with two polarities");
		if(!polar) continue;
		require(nearest(polarity.turn, group) > 1 && nearest(polarity.turn, group.laueGroup()) < 1, "the rotation doesn't reverse the polarity");
		require(pseudosymmetryVariants(emsphinx::addPolarity<double>({}, polarity.turn, group), group).size() == 1, "a crystal has two polarities");
	}

	// Chalcopyrite: three pseudosymmetric orientations with two polarities each.
	const xtal::PointGroup group("-42m");
	const auto turns = emsphinx::addPolarity<double>({cube}, Quat(root, 0, 0, root), group);
	require(turns.size() == 4 && pseudosymmetryVariants(turns, group).size() == 5, "missed a combination with the opposite polarity");
}

struct Input : ImageProcessor<double> {
	size_t size;
	explicit Input(size_t n) : size(n) {}
	size_t numPix() const override { return size; }
	void process(const float* p, double* out) override { std::copy_n(p, size, out); }
	void process(const uint8_t*, double*) override { throw std::logic_error("expected floats"); }
	void process(const uint16_t*, double*) override { throw std::logic_error("expected floats"); }
	std::unique_ptr<ImageProcessor<double>> clone() const override { return std::make_unique<Input>(*this); }
};

struct Projection : BackProjector<double> {
	size_t size;
	explicit Projection(size_t n) : size(n) {}
	double unproject(double* p, double* out, double* iq) override {
		std::copy_n(p, size, out);
		*iq = 1;
		return 1;
	}
	std::unique_ptr<BackProjector<double>> clone() const override { return std::make_unique<Projection>(*this); }
};

// The input processor only accepts float patterns. An unexpected failure
// on a worker must reach the caller, even during a grouped search.
void testWorkerFailure(Indexer<double>& worker, bool gpu) {
	using namespace emsphinx::ebsd::detail;
	const size_t pixels[] = {7, 2}; // Deliberately out of scan order.
	const PatternGroup group{pixels, 2, 5};
	std::vector<uint8_t> invalid(2 * worker.wrk.size());
	Result<double> results[2]{};
	bool saved = false;
	try {
		runBatches({1, 2, 2, 2}, {}, [&](size_t, size_t count) {
			group.index(worker, invalid.data(), results, 1, true, nullptr);
			return count;
		}, [&](auto...) { saved = true; });
	} catch(const std::runtime_error& error) {
		const std::string message = error.what();
		require(!saved, "saved a failed search");
		require(message.find("row 2, column 3. expected floats") != std::string::npos, "lost the scan position or cause");
		require((message.find("group of 2") != std::string::npos) == gpu, "wrong failing search path");
		return;
	}
	throw std::runtime_error("indexing failure was silently treated as a missing match");
}

// Index rotated copies of the distorted master, seen through a window that
// covers part of the sphere, and compare them with the known orientations.
void testIndexing(const std::string& file, bool gpu) {
	const uint16_t bw = 53;
	const auto master = distortedNickel(file, bw, 0.12);
	const auto group = master.pointGroup();
	const size_t dim = bw + 2;
	square::DiscreteSHT<double> sht(dim, bw, square::Layout::Legendre);
	std::vector<double> sphere(dim * dim * 2), window(dim * dim * 2, 0);
	std::fill_n(window.begin(), dim * dim, 1.0);
	std::vector<Complex> squared(size_t(bw) * bw), mask(size_t(bw) * bw), turned(size_t(bw) * bw);
	sht.synthesize(master.data(), sphere.data());
	for(double& v : sphere) v *= v;
	sht.analyze(sphere.data(), squared.data());
	sht.analyze(window.data(), mask.data());
	std::vector<std::unique_ptr<sphere::PhaseCorrelator<double>>> phases;
	phases.push_back(std::make_unique<sphere::NormalizedCorrelator<double>>(
		bw, master.data(), squared.data(), master.mirror(), master.nFold(), mask.data()));
	Indexer<double> plain(bw, std::make_unique<Input>(sphere.size()), std::make_unique<Projection>(sphere.size()), phases);
	testWorkerFailure(plain, gpu);

	constexpr size_t count = 200;
	std::mt19937_64 random(7);
	std::normal_distribution<double> normal;
	std::vector<Quat> truth;
	std::vector<float> patterns;
	for(size_t i = 0; i < count; ++i) {
		const Quat q = Quat(normal(random), normal(random), normal(random), normal(random)).normalize();
		double eu[3];
		xtal::qu2zyz(q.data(), eu);
		emsphinx::wigner::rotateHarmonics<double>(bw, master.data(), turned.data(), eu);
		sht.synthesize(turned.data(), sphere.data());
		for(size_t j = 0; j < sphere.size(); ++j) patterns.push_back(float(sphere[j] * window[j]));
		truth.push_back(q);
	}

	// The same fixed rotation relates every result to its known orientation.
	// Take it from the first pattern that agrees with most of the others.
	auto wrong = [&](const std::vector<Result<double>>& results, size_t ranks) {
		auto orientation = [&](size_t i) { return Quat(results[i*ranks].qu[0], results[i*ranks].qu[1], results[i*ranks].qu[2], results[i*ranks].qu[3]).conj(); };
		size_t best = count;
		const auto* ops = reinterpret_cast<const Quat*>(group.rotOps<double>());
		for(size_t i = 0; i < 10; ++i) {
			for(size_t s = 0; s < group.numRotOps(); ++s) {
				const Quat frame = orientation(i) * ops[s] * truth[i].conj();
				size_t misses = 0;
				for(size_t j = 0; j < count; ++j) misses += nearest((frame * truth[j]).conj() * orientation(j), group) > 2;
				best = std::min(best, misses);
			}
		}
		return best;
	};
	auto index = [&](Indexer<double>& indexer, bool refine) {
		const size_t ranks = 1 + indexer.pSym.front().size();
		std::vector<Result<double>> results(count * ranks);
		for(size_t i = 0; i < count; ++i) indexer.indexImage(patterns.data() + i * sphere.size(), results.data() + i * ranks, ranks, refine);
		return results;
	};
	const size_t before = wrong(index(plain, true), 1);
	std::cout << "wrong of " << count << " without a check: " << before << '\n';
	require(before > count / 20 && before < count * 2 / 3, "the test patterns do not cause wrong picks");

	plain.pSymGroups.front() = group;
	std::vector<std::vector<Result<double>>> all;
	for(const Quat& turn : {cube, cube.conj()}) {
		plain.pSym.front() = pseudosymmetryVariants(std::vector<Quat>{turn}, group);
		const auto indexer = plain.clone();//workers must inherit the rotations
		require(indexer->pSym.front().size() == 2, "a copied indexer lost its rotations");
		for(bool refine : {true, false}) all.push_back(index(*indexer, refine));
		const size_t after = wrong(all.back(), 3);
		std::cout << "wrong with a check: " << after << '\n';
		require(after == 0, "a pseudosymmetric orientation was kept");
		for(bool refine : {true, false}) {
			std::vector<Result<double>> batch(count * 3, {0, 0, -1, {}});
			require(indexer->tryIndexBatch(patterns.data(), count, batch.data(), 3, refine) == gpu, "wrong use of the grouped search");
			if(gpu) all.push_back(std::move(batch));
		}
	}
	for(const auto& results : all) {
		require(wrong(results, 3) == 0, "a search path kept a pseudosymmetric orientation");
		for(size_t i = 0; i < count; ++i) {
			const auto* r = &results[i*3];
			require(r[0].corr >= r[1].corr && r[1].corr >= r[2].corr, "matches are out of order");
			require(r[0].phase == 0 && r[1].phase == 0 && r[2].phase == 0, "a pseudosymmetric orientation is missing");
			for(size_t j = 0; j < 3; ++j) require(std::abs(r[j].corr - all.front()[i*3+j].corr) < 1e-6, "search paths disagree");
		}
	}

	// Starts 1.12 degrees away can refine back to the original peak. Include
	// the true alternatives too, so a duplicate cannot hide the runner-up.
	const double half = 0.56 * std::acos(-1.0) / 180;
	const Quat smallTurn(std::cos(half), 0, 0, std::sin(half));
	plain.pSym.front() = pseudosymmetryVariants(std::vector<Quat>{smallTurn, cube}, group);
	const auto worker = plain.clone();
	const size_t ranks = 1 + worker->pSym.front().size();
	const size_t sample = 12;
	std::vector<Result<double>> results(sample * ranks, {0, 0, -1, {}});
	if(!worker->tryIndexBatch(patterns.data(), sample, results.data(), ranks, false)) {
		require(!gpu, "duplicate check missed the grouped search");
		for(size_t i = 0; i < sample; ++i)
			worker->indexImage(patterns.data() + i * sphere.size(), results.data() + i * ranks, ranks, false);
	}
	size_t merged = 0;
	for(size_t i = 0; i < sample; ++i) {
		const auto* row = &results[i * ranks];
		if(row[ranks-1].phase == -1) ++merged;
		require(row[1].phase == 0, "lost the distinct runner-up");
		require(std::abs(row[1].corr - all.front()[3*i+1].corr) < 1e-6, "a duplicate replaced the runner-up");
	}
	require(merged != 0, "no converged duplicates were merged");
}

} // namespace

int main(int argc, char* argv[]) {
	try {
		if(argc != 3) throw std::runtime_error("expected the nickel master pattern and whether to use the GPU");
		const std::string nickel(argv[1]);
		emsphinx::Runtime runtime(argc, argv);
		testVariants();
		testDistinctRanks();
		testWarning(nickel);
		testSimilarity(nickel);
		testSearchSampling(nickel);
		testPolarity(nickel);
		testIndexing(nickel, argv[2] == std::string("1"));
	} catch(const std::exception& error) {
		std::cerr << error.what() << '\n';
		return 1;
	}
}
