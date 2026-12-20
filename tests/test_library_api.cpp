#include "test_framework.h"

// Bug #13 regression: including BOTH packjpglib.h and packjpgdll.h in the same translation unit must compile cleanly!
#include "packjpglib.h"
#include "packjpgdll.h"
#include "dev_tools.h"
#include "path_utils.h"
#include "aricoder.h"
#include "jpeg_codec.h"
#include "pjg_codec.h"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>
#include <thread>
#include <vector>

#if !defined(_WIN32) && !defined(WIN32)
#include <sys/stat.h>
#endif

namespace {

// Valid 8x8 grayscale baseline JPEG (DC=0 -> '00', AC EOB -> '0', padded '11111' -> 0x1F)
std::vector<unsigned char> make_minimal_jpeg() {
	std::vector<unsigned char> jpg = {
		0xFF, 0xD8,
		0xFF, 0xDB, 0x00, 0x43, 0x00,
	};
	jpg.insert(jpg.end(), 64, 16);
	const unsigned char tail[] = {
		0xFF, 0xC0, 0x00, 0x0B, 0x08, 0x00, 0x08, 0x00, 0x08, 0x01, 0x01, 0x11, 0x00,
		0xFF, 0xC4, 0x00, 0x1F, 0x00,
		0x00, 0x01, 0x05, 0x01, 0x01, 0x01, 0x01, 0x01, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
		0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0A, 0x0B,
		0xFF, 0xC4, 0x00, 0x14, 0x10,
		0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
		0x00,
		0xFF, 0xDA, 0x00, 0x08, 0x01, 0x01, 0x00, 0x00, 0x3F, 0x00,
		0x1F, 0xFF, 0xD9,
	};
	jpg.insert(jpg.end(), std::begin(tail), std::end(tail));
	return jpg;
}

} // namespace

TEST_CASE("library: version, PJGLIB_MSG_SIZE, pjglib_free, and IEEE subnormal preservation") {
	REQUIRE_EQ(int(PJGLIB_MSG_SIZE), 128);
	pjglib_free(nullptr);

	// Bug #13 regression: linking packJPG must NOT enable FTZ/DAZ via -ffast-math crtfastmath.o
	volatile double subnormal = std::numeric_limits<double>::denorm_min();
	volatile double halved = subnormal * 1.0;
	REQUIRE(halved > 0.0);

	const char* ver = pjglib_version_info();
	const char* name = pjglib_short_name();
	REQUIRE(ver != nullptr);
	REQUIRE(name != nullptr);
	REQUIRE(std::strstr(ver, "v2.5o (12/19/2026)") != nullptr);
	REQUIRE_EQ(std::string(name), std::string("packJPG v2.5o"));
}

TEST_CASE("library: memory-to-memory compress/decompress via pjglib_free and out_type validation") {
	auto jpg = make_minimal_jpeg();
	char msg[PJGLIB_MSG_SIZE] = {0};

	unsigned char* pjg_buf = nullptr;
	unsigned int pjg_size = 0;
	pjglib_init_streams(jpg.data(), 1, static_cast<int>(jpg.size()), nullptr, 1);
	REQUIRE(pjglib_convert_stream2mem(&pjg_buf, &pjg_size, msg));
	REQUIRE(pjg_buf != nullptr);
	REQUIRE(pjg_size > 2);
	REQUIRE_EQ(char(pjg_buf[0]), 'J');
	REQUIRE_EQ(char(pjg_buf[1]), 'S');

	unsigned char* rt_buf = nullptr;
	unsigned int rt_size = 0;
	pjglib_init_streams(pjg_buf, 1, static_cast<int>(pjg_size), nullptr, 1);
	REQUIRE(pjglib_convert_stream2mem(&rt_buf, &rt_size, msg));
	REQUIRE(rt_buf != nullptr);
	REQUIRE_EQ(std::size_t(rt_size), jpg.size());
	REQUIRE_EQ(std::memcmp(rt_buf, jpg.data(), jpg.size()), 0);

	pjglib_free(pjg_buf);
	pjglib_free(rt_buf);

	// Bug #13 regression: pjglib_convert_stream2mem must reject sessions initialized with out_type != 1
	pjg_test::TempTestDir tmp_dir("pjglib_outtype");
	const auto dummy_file_p = tmp_dir.path() / "unused_target.pjg";
	const auto dummy_file   = path_to_utf8(dummy_file_p);
	unsigned char* wrong_buf = reinterpret_cast<unsigned char*>(std::uintptr_t(0x1));
	unsigned int wrong_sz = 999;
	pjglib_init_streams(jpg.data(), 1, static_cast<int>(jpg.size()), const_cast<char*>(dummy_file.c_str()), 0);
	REQUIRE(!pjglib_convert_stream2mem(&wrong_buf, &wrong_sz, msg));
	REQUIRE(wrong_buf == nullptr);
	REQUIRE_EQ(wrong_sz, 0u);
	REQUIRE(!std::filesystem::exists(dummy_file_p));
}

TEST_CASE("library: file-to-file round-trip and recovery after invalid input") {
	pjg_test::TempTestDir tmp_dir("pjglib_f2f");
	const auto in_jpg_p  = tmp_dir.path() / "pjglib_test_in.jpg";
	const auto out_pjg_p = tmp_dir.path() / "pjglib_test_out.pjg";
	const auto rt_jpg_p  = tmp_dir.path() / "pjglib_test_rt.jpg";
	const auto in_jpg    = path_to_utf8(in_jpg_p);
	const auto out_pjg   = path_to_utf8(out_pjg_p);
	const auto rt_jpg    = path_to_utf8(rt_jpg_p);

	auto jpg = make_minimal_jpeg();
	{
		std::ofstream ofs(in_jpg_p, std::ios::binary);
		ofs.write(reinterpret_cast<const char*>(jpg.data()), static_cast<std::streamsize>(jpg.size()));
	}

	// First feed an unknown/corrupt input and ensure subsequent valid call succeeds cleanly
	unsigned char bad_magic[8] = {'N', 'O', 'T', '_', 'J', 'P', 'G', '!'};
	char msg[256] = {0};
	unsigned char* dummy_out = nullptr;
	unsigned int dummy_sz = 0;
	pjglib_init_streams(bad_magic, 1, sizeof(bad_magic), nullptr, 1);
	REQUIRE(!pjglib_convert_stream2mem(&dummy_out, &dummy_sz, msg));
	REQUIRE(std::strlen(msg) > 0);

	std::vector<char> in_mut(in_jpg.begin(), in_jpg.end());
	in_mut.push_back('\0');
	std::vector<char> pjg_mut(out_pjg.begin(), out_pjg.end());
	pjg_mut.push_back('\0');
	std::vector<char> rt_mut(rt_jpg.begin(), rt_jpg.end());
	rt_mut.push_back('\0');

	REQUIRE(pjglib_convert_file2file(in_mut.data(), pjg_mut.data(), msg));
	REQUIRE(pjglib_convert_file2file(pjg_mut.data(), rt_mut.data(), msg));

	std::vector<unsigned char> restored;
	{
		std::ifstream ifs(rt_jpg_p, std::ios::binary);
		restored.assign((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
	}
	REQUIRE(restored == jpg);
}

TEST_CASE("library: FILE* stream2stream round-trip, closed-FILE* session reset safety, and clean discard") {
	pjg_test::TempTestDir tmp_dir("pjglib_fp");
	const auto in_path_p  = tmp_dir.path() / "pjglib_fp_in.bin";
	const auto mid_path_p = tmp_dir.path() / "pjglib_fp_mid.bin";
	const auto out_path_p = tmp_dir.path() / "pjglib_fp_out.bin";
	const auto in_path    = path_to_utf8(in_path_p);
	const auto mid_path   = path_to_utf8(mid_path_p);
	const auto out_path   = path_to_utf8(out_path_p);

	const auto jpg = make_minimal_jpeg();
	{
		std::ofstream ofs(in_path_p, std::ios::binary);
		ofs.write(reinterpret_cast<const char*>(jpg.data()), static_cast<std::streamsize>(jpg.size()));
	}

	char msg[256] = {0};
	{
		FILE* fin = fopen_utf8(in_path, "rb");
		FILE* fout = fopen_utf8(mid_path, "wb");
		REQUIRE(fin != nullptr && fout != nullptr);
		pjglib_init_streams(fin, 2, 0, fout, 2);
		REQUIRE(pjglib_convert_stream2stream(msg));
		std::fclose(fin);
		std::fclose(fout);
	}
	{
		FILE* fin = fopen_utf8(mid_path, "rb");
		FILE* fout = fopen_utf8(out_path, "wb");
		REQUIRE(fin != nullptr && fout != nullptr);
		pjglib_init_streams(fin, 2, 0, fout, 2);
		REQUIRE(pjglib_convert_stream2stream(msg));
		std::fclose(fin);
		std::fclose(fout);
	}
	{
		std::ifstream ifs(out_path_p, std::ios::binary);
		std::vector<unsigned char> restored((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
		REQUIRE(restored == jpg);
	}

	// Bug #12 regression: abandoned pjglib_init_streams(..., out_type=2) followed by fclose() and re-init must NOT touch closed FILE*!
	{
		FILE* fin = fopen_utf8(in_path, "rb");
		FILE* fout = fopen_utf8(out_path, "wb");
		REQUIRE(fin != nullptr && fout != nullptr);
		pjglib_init_streams(fin, 2, 0, fout, 2);
		std::fclose(fin);
		std::fclose(fout);
		pjglib_init_streams(const_cast<unsigned char*>(jpg.data()), 1, static_cast<int>(jpg.size()), nullptr, 1);
		unsigned char* mem_out = nullptr;
		unsigned int mem_sz = 0;
		REQUIRE(pjglib_convert_stream2mem(&mem_out, &mem_sz, msg));
		pjglib_free(mem_out);
	}

	// Corrupt input with FILE* output must leave output FILE* completely empty
	{
		std::ofstream ofs(in_path_p, std::ios::binary);
		ofs.write("JS\x19\xff\xff\xff", 6);
	}
	{
		FILE* fin = fopen_utf8(in_path, "rb");
		FILE* fout = fopen_utf8(out_path, "wb");
		REQUIRE(fin != nullptr && fout != nullptr);
		pjglib_init_streams(fin, 2, 0, fout, 2);
		REQUIRE(!pjglib_convert_stream2stream(msg));
		std::fclose(fin);
		std::fclose(fout);
		REQUIRE_EQ(std::filesystem::file_size(out_path_p), std::uintmax_t(0));
	}

	// Null/invalid pjglib_init_streams arguments fail gracefully
	pjglib_init_streams(nullptr, 0, 0, nullptr, 1);
	REQUIRE(!pjglib_convert_stream2stream(msg));
	pjglib_init_streams(nullptr, 1, 10, nullptr, 1);
	REQUIRE(!pjglib_convert_stream2stream(msg));
	pjglib_init_streams(nullptr, 2, 0, nullptr, 1);
	REQUIRE(!pjglib_convert_stream2stream(msg));
}

TEST_CASE("library: valid 256-symbol depth-16 AC Huffman table (262 internal nodes) round-trips") {
	std::vector<unsigned char> jpg = {
		0xFF, 0xD8,
		0xFF, 0xDB, 0x00, 0x43, 0x00,
	};
	jpg.insert(jpg.end(), 64, 16);
	const unsigned char sof_and_dc[] = {
		0xFF, 0xC0, 0x00, 0x0B, 0x08, 0x00, 0x08, 0x00, 0x08, 0x01, 0x01, 0x11, 0x00,
		0xFF, 0xC4, 0x00, 0x14, 0x00,
		0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
		0x00,
	};
	jpg.insert(jpg.end(), std::begin(sof_and_dc), std::end(sof_and_dc));

	const unsigned char ac_hdr[] = {
		0xFF, 0xC4, 0x01, 0x13, 0x10,
		0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01, 0xFF,
	};
	jpg.insert(jpg.end(), std::begin(ac_hdr), std::end(ac_hdr));
	for (int s = 0; s < 256; ++s) {
		jpg.push_back(static_cast<unsigned char>(s));
	}
	const unsigned char sos_and_scan[] = {
		0xFF, 0xDA, 0x00, 0x08, 0x01, 0x01, 0x00, 0x00, 0x3F, 0x00,
		0x00, 0x00,
		0xFF, 0xD9,
	};
	jpg.insert(jpg.end(), std::begin(sos_and_scan), std::end(sos_and_scan));

	unsigned char* pjg = nullptr;
	unsigned int pjg_sz = 0;
	pjglib_init_streams(jpg.data(), 1, static_cast<int>(jpg.size()), nullptr, 1);
	REQUIRE(pjglib_convert_stream2mem(&pjg, &pjg_sz, nullptr));

	unsigned char* rt = nullptr;
	unsigned int rt_sz = 0;
	pjglib_init_streams(pjg, 1, static_cast<int>(pjg_sz), nullptr, 1);
	REQUIRE(pjglib_convert_stream2mem(&rt, &rt_sz, nullptr));
	REQUIRE_EQ(std::size_t(rt_sz), jpg.size());
	REQUIRE_EQ(std::memcmp(rt, jpg.data(), jpg.size()), 0);

	pjglib_free(pjg);
	pjglib_free(rt);
}

TEST_CASE("library: atomic staging preserves pre-existing target file on warning or decode failure (Finding #9)") {
	pjg_test::TempTestDir tmp_dir("pjglib_atomic");
	const auto in_jpg_p       = tmp_dir.path() / "pjglib_safe_in.jpg";
	const auto important_p    = tmp_dir.path() / "pjglib_important.pjg";
	const auto bad_in_p       = tmp_dir.path() / "pjglib_not_an_image.bin";
	const auto warn_jpg_p     = tmp_dir.path() / "pjglib_warn.jpg";
	const auto corrupt_jpg_p  = tmp_dir.path() / "pjglib_corrupt.jpg";
	const auto untouched_p    = tmp_dir.path() / "pjglib_untouched_out.pjg";
	const auto pre_existing_p = tmp_dir.path() / "pjglib_preexisting.bin";

	const auto in_jpg           = path_to_utf8(in_jpg_p);
	const auto important_pjg    = path_to_utf8(important_p);
	const auto bad_in           = path_to_utf8(bad_in_p);
	const auto warn_jpg_path    = path_to_utf8(warn_jpg_p);
	const auto corrupt_jpg_path = path_to_utf8(corrupt_jpg_p);
	const auto untouched_out    = path_to_utf8(untouched_p);
	const auto pre_existing     = path_to_utf8(pre_existing_p);

	const auto jpg = make_minimal_jpeg();
	{
		std::ofstream ofs(in_jpg_p, std::ios::binary);
		ofs.write(reinterpret_cast<const char*>(jpg.data()), static_cast<std::streamsize>(jpg.size()));
	}
	{
		std::ofstream ofs(bad_in_p, std::ios::binary);
		ofs.write("NOT_A_JPEG_OR_PJG", 17);
	}
	{
		// Valid JPEG magic + unknown marker FF F0 -> passes header read, triggers errorlevel=1 warning in strict mode!
		auto warn_jpg = jpg;
		const unsigned char unk[] = {0xFF, 0xF0, 0x00, 0x04, 'X', 'Y'};
		warn_jpg.insert(warn_jpg.begin() + 2, std::begin(unk), std::end(unk));
		std::ofstream ofs(warn_jpg_p, std::ios::binary);
		ofs.write(reinterpret_cast<const char*>(warn_jpg.data()), static_cast<std::streamsize>(warn_jpg.size()));
	}
	{
		// Valid JPEG magic + truncated header -> fails in read_jpeg AFTER magic check!
		const unsigned char trunc_jpg[] = {0xFF, 0xD8, 0xFF, 0xC0, 0x00, 0x0B, 0x08};
		std::ofstream ofs(corrupt_jpg_p, std::ios::binary);
		ofs.write(reinterpret_cast<const char*>(trunc_jpg), sizeof(trunc_jpg));
	}
	{
		std::ofstream ofs(pre_existing_p, std::ios::binary);
		ofs.write("KEEP_ME", 7);
	}

	char msg[256] = {0};

	// 1. Create a valid important_pjg and snapshot its exact bytes
	REQUIRE(pjglib_convert_file2file(in_jpg.c_str(), important_pjg.c_str(), msg));
	REQUIRE(std::filesystem::exists(important_p));
	std::vector<unsigned char> expected_pjg_bytes;
	{
		std::ifstream ifs(important_p, std::ios::binary);
		expected_pjg_bytes.assign((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
	}
	REQUIRE(expected_pjg_bytes.size() > 10);

	// 2. Bug #9 regression: converting a warning JPEG or corrupt JPEG onto important_pjg MUST leave important_pjg 100% intact!
	REQUIRE(!pjglib_convert_file2file(warn_jpg_path.c_str(), important_pjg.c_str(), msg));
	REQUIRE(std::filesystem::exists(important_p));
	{
		std::ifstream ifs(important_p, std::ios::binary);
		const std::vector<unsigned char> after_warn((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
		REQUIRE(after_warn == expected_pjg_bytes);
	}

	REQUIRE(!pjglib_convert_file2file(corrupt_jpg_path.c_str(), important_pjg.c_str(), msg));
	REQUIRE(std::filesystem::exists(important_p));
	{
		std::ifstream ifs(important_p, std::ios::binary);
		const std::vector<unsigned char> after_corrupt((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
		REQUIRE(after_corrupt == expected_pjg_bytes);
	}

	// 3. Missing input and self-clobber also leave all existing files intact
	const auto missing_in = path_to_utf8(tmp_dir.path() / "pjglib_definitely_missing_input.jpg");
	REQUIRE(!pjglib_convert_file2file(missing_in.c_str(), untouched_out.c_str(), msg));
	REQUIRE(!std::filesystem::exists(untouched_p));
	REQUIRE(!pjglib_convert_stream2stream(msg));
	REQUIRE(std::filesystem::exists(important_p));

	REQUIRE(!pjglib_convert_file2file(in_jpg.c_str(), in_jpg.c_str(), msg));
	REQUIRE_EQ(std::filesystem::file_size(in_jpg_p), jpg.size());

	REQUIRE(!pjglib_convert_file2file(bad_in.c_str(), untouched_out.c_str(), msg));
	REQUIRE(!std::filesystem::exists(untouched_p));
	REQUIRE(!pjglib_convert_file2file(bad_in.c_str(), pre_existing.c_str(), msg));
	REQUIRE_EQ(std::filesystem::file_size(pre_existing_p), std::uintmax_t(7));

	pjglib_init_streams(const_cast<unsigned char*>(jpg.data()), 1, static_cast<int>(jpg.size()), nullptr, 1);
	REQUIRE(!pjglib_convert_stream2stream(msg));
}

TEST_CASE("library: file2file supports special targets (/dev/null, FIFO), writes through symlinks, and preserves file permissions") {
	pjg_test::TempTestDir tmp_dir("pjg_ut_special");
	const auto jpg = make_minimal_jpeg();
	const auto in_jpg_p = tmp_dir.path() / "src.jpg";
	const auto in_jpg   = path_to_utf8(in_jpg_p);
	{
		std::ofstream ofs(in_jpg_p, std::ios::binary);
		ofs.write(reinterpret_cast<const char*>(jpg.data()), static_cast<std::streamsize>(jpg.size()));
	}

	char msg[256] = {0};

#if defined(_WIN32) || defined(WIN32)
	REQUIRE(pjglib_convert_file2file(in_jpg.c_str(), "NUL", msg));
	REQUIRE(std::strstr(msg, "(0.00%)") == nullptr);
	const auto dir_nul = path_to_utf8(tmp_dir.path() / "NUL");
	REQUIRE(pjglib_convert_file2file(in_jpg.c_str(), dir_nul.c_str(), msg));
	REQUIRE(std::strstr(msg, "(0.00%)") == nullptr);
#else
	// 1. Direct write to character device /dev/null reports non-zero compression ratio (Bug #8)
	REQUIRE(pjglib_convert_file2file(in_jpg.c_str(), "/dev/null", msg));
	REQUIRE(std::strstr(msg, "(0.00%)") == nullptr);

	// 2. Direct write to a POSIX FIFO named pipe without replacing the FIFO inode, AND zero bytes flushed on corrupt input (Bug #8)
	const auto fifo_path_p = tmp_dir.path() / "out_pipe.pjg";
	const auto fifo_path   = path_to_utf8(fifo_path_p);
	if (::mkfifo(fifo_path.c_str(), 0600) == 0) {
		const auto bad_pjg_p = tmp_dir.path() / "bad_fifo_src.pjg";
		{
			std::ofstream ofs(bad_pjg_p, std::ios::binary);
			ofs.write("JS\x19\xFF\xFF\xFF", 6);
		}
		std::vector<unsigned char> aborted_fifo_bytes;
		std::thread abort_reader([&]() {
			std::ifstream ifs(fifo_path_p, std::ios::binary);
			aborted_fifo_bytes.assign((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
		});
		const auto bad_pjg_u8 = path_to_utf8(bad_pjg_p);
		REQUIRE(!pjglib_convert_file2file(bad_pjg_u8.c_str(), fifo_path.c_str(), msg));
		abort_reader.join();
		REQUIRE(aborted_fifo_bytes.empty());

		std::vector<unsigned char> piped_pjg;
		std::thread reader([&]() {
			std::ifstream ifs(fifo_path_p, std::ios::binary);
			piped_pjg.assign((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
		});
		REQUIRE(pjglib_convert_file2file(in_jpg.c_str(), fifo_path.c_str(), msg));
		reader.join();
		REQUIRE(std::strstr(msg, "(0.00%)") == nullptr);

		std::error_code ec;
		REQUIRE(std::filesystem::is_fifo(fifo_path_p, ec));
		REQUIRE(piped_pjg.size() > 10);

		unsigned char* rt_buf = nullptr;
		unsigned int rt_size = 0;
		pjglib_init_streams(piped_pjg.data(), 1, static_cast<int>(piped_pjg.size()), nullptr, 1);
		REQUIRE(pjglib_convert_stream2mem(&rt_buf, &rt_size, msg));
		REQUIRE_EQ(std::size_t(rt_size), jpg.size());
		REQUIRE(std::memcmp(rt_buf, jpg.data(), jpg.size()) == 0);
		pjglib_free(rt_buf);
	}

	// 3. Symlink write-through + 0600 private file permission preservation on overwrite
	const auto real_dir = tmp_dir.path() / "real_sub";
	std::filesystem::create_directories(real_dir);
	const auto real_pjg = path_to_utf8(real_dir / "secret.pjg");
	{
		std::ofstream ofs(real_dir / "secret.pjg", std::ios::binary);
		ofs.write("OLD", 3);
	}
	REQUIRE_EQ(::chmod(real_pjg.c_str(), 0600), 0);

	const auto link_pjg = path_to_utf8(tmp_dir.path() / "link_to_secret.pjg");
	std::error_code sym_ec;
	std::filesystem::create_symlink(real_dir / "secret.pjg", tmp_dir.path() / "link_to_secret.pjg", sym_ec);
	REQUIRE(!sym_ec);

	// Self-clobber through a symlink pointing at the input file must still be refused!
	const auto link_to_in = path_to_utf8(tmp_dir.path() / "link_to_src.jpg");
	std::filesystem::create_symlink(in_jpg_p, tmp_dir.path() / "link_to_src.jpg", sym_ec);
	REQUIRE(!sym_ec);
	REQUIRE(!pjglib_convert_file2file(in_jpg.c_str(), link_to_in.c_str(), msg));
	REQUIRE_EQ(std::filesystem::file_size(in_jpg_p), jpg.size());

	// Overwriting link_pjg must keep link_pjg as a symlink, update real_pjg, and preserve 0600 mode!
	REQUIRE(pjglib_convert_file2file(in_jpg.c_str(), link_pjg.c_str(), msg));
	REQUIRE(std::filesystem::is_symlink(tmp_dir.path() / "link_to_secret.pjg"));

	struct stat st{};
	REQUIRE_EQ(::stat(real_pjg.c_str(), &st), 0);
	REQUIRE_EQ(static_cast<unsigned int>(st.st_mode & 0777u), 0600u);

	const auto rt_jpg_p = tmp_dir.path() / "roundtrip.jpg";
	const auto rt_jpg   = path_to_utf8(rt_jpg_p);
	REQUIRE(pjglib_convert_file2file(real_pjg.c_str(), rt_jpg.c_str(), msg));
	{
		std::ifstream ifs(rt_jpg_p, std::ios::binary);
		const std::vector<unsigned char> got((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
		REQUIRE(got == jpg);
	}

	// 4. Dangling symlink write-through creates the linked target while keeping the symlink intact
	const auto dangling_target_p = real_dir / "created_through_dangling.pjg";
	const auto dangling_link_p   = tmp_dir.path() / "dangling_out.pjg";
	std::filesystem::create_symlink(dangling_target_p, dangling_link_p, sym_ec);
	REQUIRE(!sym_ec);
	const auto dangling_link = path_to_utf8(dangling_link_p);
	REQUIRE(pjglib_convert_file2file(in_jpg.c_str(), dangling_link.c_str(), msg));
	REQUIRE(std::filesystem::is_symlink(dangling_link_p));
	REQUIRE(std::filesystem::is_regular_file(dangling_target_p));
#endif
}

TEST_CASE("dev_tools: dump_errfile preserves pipeline error, F_PJG dump_info & collmode bounds, and overwrite symlink rules") {
	pjg_test::TempTestDir tmp_dir("pjg_ut_devtools");
	const auto jpg = make_minimal_jpeg();
	const auto in_jpg_p = tmp_dir.path() / "sample.jpg";
	const auto in_jpg   = path_to_utf8(in_jpg_p);
	{
		std::ofstream ofs(in_jpg_p, std::ios::binary);
		ofs.write(reinterpret_cast<const char*>(jpg.data()), static_cast<std::streamsize>(jpg.size()));
	}

	// 1. If opening the .err.nfo sidecar fails (target is an existing directory), dump_errfile must NOT clobber ctx.errormessage!
	const auto occupied_err_dir = tmp_dir.path() / "sample.err.nfo";
	std::filesystem::create_directories(occupied_err_dir);
	{
		CodecContext err_ctx;
		err_ctx.errorlevel = 2;
		err_ctx.error_stage = StageId::ReadJpeg;
		err_ctx.errormessage = "original codec failure reason";
		REQUIRE(!dump_errfile(err_ctx, in_jpg, /*overwrite=*/true));
		REQUIRE_EQ(err_ctx.errorlevel, 2);
		REQUIRE_EQ(err_ctx.errormessage, std::string("original codec failure reason"));
	}

	// 2. Bug #16: F_PJG A_TXT_INFO prints pjgfilename & zero-padded FF%02X, and invalid collmode is rejected cleanly!
	{
		const auto in_pjg_p = tmp_dir.path() / "archive_src.pjg";
		const auto in_pjg   = path_to_utf8(in_pjg_p);
		REQUIRE(pjglib_convert_file2file(in_jpg.c_str(), in_pjg.c_str(), nullptr));

		CodecContext pjg_ctx;
		pjg_ctx.action      = A_TXT_INFO;
		pjg_ctx.filetype    = F_PJG;
		pjg_ctx.pjgfilename = in_pjg;
		pjg_ctx.str_in      = std::make_unique<FileReader>(in_pjg);
		unsigned char magic[2]{};
		REQUIRE_EQ(pjg_ctx.str_in->read(magic, 2), std::size_t(2));
		run_dev_action(pjg_ctx, in_pjg, 0, /*overwrite=*/true, nullptr);
		REQUIRE_EQ(pjg_ctx.errorlevel, 0);
		{
			std::ifstream ifs(tmp_dir.path() / "archive_src.nfo");
			std::string nfo((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
			REQUIRE(nfo.find("archive_src.pjg") != std::string::npos);
			REQUIRE(nfo.find(" FFDB") != std::string::npos);
		}

		CodecContext bad_coll;
		bad_coll.action      = A_COLL_DUMP;
		bad_coll.filetype    = F_JPG;
		bad_coll.jpgfilename = in_jpg;
		bad_coll.str_in      = std::make_unique<FileReader>(in_jpg);
		REQUIRE_EQ(bad_coll.str_in->read(magic, 2), std::size_t(2));
		run_dev_action(bad_coll, in_jpg, 99, /*overwrite=*/true, nullptr);
		REQUIRE_EQ(bad_coll.errorlevel, 2);
	}

#if !defined(_WIN32) && !defined(WIN32)
	// 3. run_dev_action (A_TXT_INFO): overwrite=false preserves symlink at sample.nfo and writes sample_.nfo;
	//    overwrite=true writes through symlink at sample.nfo into linked_target.nfo!
	const auto linked_nfo_p = tmp_dir.path() / "linked_target.nfo";
	{
		std::ofstream ofs(linked_nfo_p);
		ofs << "OLD_NFO";
	}
	const auto sym_nfo_p = tmp_dir.path() / "sample.nfo";
	std::error_code sym_ec;
	std::filesystem::create_symlink(linked_nfo_p, sym_nfo_p, sym_ec);
	REQUIRE(!sym_ec);

	auto run_txt_info = [&](bool ovw) {
		CodecContext ctx;
		ctx.action = A_TXT_INFO;
		ctx.filetype = F_JPG;
		ctx.jpgfilename = in_jpg;
		ctx.str_in = std::make_unique<FileReader>(in_jpg);
		unsigned char magic[2]{};
		REQUIRE_EQ(ctx.str_in->read(magic, 2), std::size_t(2));
		run_dev_action(ctx, in_jpg, 0, ovw, nullptr);
		REQUIRE_EQ(ctx.errorlevel, 0);
	};

	run_txt_info(/*ovw=*/false);
	REQUIRE(std::filesystem::is_symlink(sym_nfo_p));
	REQUIRE(std::filesystem::is_regular_file(tmp_dir.path() / "sample_.nfo"));
	{
		std::ifstream ifs(linked_nfo_p);
		std::string s((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
		REQUIRE_EQ(s, std::string("OLD_NFO"));
	}

	run_txt_info(/*ovw=*/true);
	REQUIRE(std::filesystem::is_symlink(sym_nfo_p));
	{
		std::ifstream ifs(linked_nfo_p);
		std::string s((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
		REQUIRE(s.find("Infofile for JPEG image") != std::string::npos);
	}
#endif

	// 4. Session precondition guards: uninitialized convert, stream2stream on mem out, and null out_file/out_size pointers
	char msg[PJGLIB_MSG_SIZE] = {};
	REQUIRE(!pjglib_convert_stream2stream(msg));
	REQUIRE(std::string(msg).find("streams not initialized") != std::string::npos);

	pjglib_init_streams(const_cast<unsigned char*>(jpg.data()), 1, static_cast<int>(jpg.size()), nullptr, 1);
	REQUIRE(!pjglib_convert_stream2stream(msg));
	REQUIRE(std::string(msg).find("null") != std::string::npos);

	unsigned int dummy_sz = 99;
	pjglib_init_streams(const_cast<unsigned char*>(jpg.data()), 1, static_cast<int>(jpg.size()), nullptr, 1);
	REQUIRE(!pjglib_convert_stream2mem(nullptr, &dummy_sz, msg));
	REQUIRE_EQ(dummy_sz, 0u);

	unsigned char* dummy_ptr = reinterpret_cast<unsigned char*>(std::uintptr_t(1));
	pjglib_init_streams(const_cast<unsigned char*>(jpg.data()), 1, static_cast<int>(jpg.size()), nullptr, 1);
	REQUIRE(!pjglib_convert_stream2mem(&dummy_ptr, nullptr, msg));
	REQUIRE(dummy_ptr == nullptr);

	// 5. pjglib_init_streams invalid in_type / out_type / short / unknown-magic branches + convert_memory error_msg + StageReporter(-v2)
	pjglib_init_streams(nullptr, 99, 0, nullptr, 1);
	REQUIRE(!pjglib_convert_stream2stream(msg));
	REQUIRE(std::string(msg).find("Invalid input type") != std::string::npos);

	pjglib_init_streams(const_cast<unsigned char*>(jpg.data()), 1, static_cast<int>(jpg.size()), nullptr, 0);
	REQUIRE(!pjglib_convert_stream2stream(msg));
	REQUIRE(std::string(msg).find("null or empty output filename") != std::string::npos);

	pjglib_init_streams(const_cast<unsigned char*>(jpg.data()), 1, static_cast<int>(jpg.size()), nullptr, 2);
	REQUIRE(!pjglib_convert_stream2stream(msg));
	REQUIRE(std::string(msg).find("null FILE*") != std::string::npos);

	const unsigned char one_byte = 0xFF;
	pjglib_init_streams(const_cast<unsigned char*>(&one_byte), 1, 1, nullptr, 1);
	REQUIRE(!pjglib_convert_stream2mem(&dummy_ptr, &dummy_sz, msg));

	std::string cm_err;
	std::vector<std::uint8_t> cm_out = {1, 2, 3};
	REQUIRE(!packjpg::convert_memory(nullptr, 0, cm_out, &cm_err));
	REQUIRE(cm_out.empty() && !cm_err.empty());
	const std::uint8_t bad_magic[4] = {'P', 'N', 'G', '!'};
	REQUIRE(!packjpg::convert_memory(bad_magic, 4, cm_out, &cm_err));
	REQUIRE(cm_err.find("unknown") != std::string::npos);

	FILE* rep_fp = std::tmpfile();
	if (rep_fp != nullptr) {
		StageReporter rep{rep_fp, 2};
		CodecContext v2_ctx;
		v2_ctx.filetype = F_JPG;
		v2_ctx.str_in   = std::make_unique<MemoryReader>(jpg.data(), jpg.size());
		unsigned char m2[2]{};
		v2_ctx.str_in->read(m2, 2);
		v2_ctx.str_out  = std::make_unique<MemoryWriter>();
		v2_ctx.reset_buffers();
		process_standard_file(v2_ctx, &rep);
		rep.on_begin(StageId::CompareOutput);
		rep.on_end(false, 0);
		std::fclose(rep_fp);
	}
}

TEST_CASE("library: recode_jpeg restart marker round-trip does not write past rstp") {
	// Valid 16x8 grayscale baseline JPEG with DRI (rsti = 1) and RST0 between MCUs.
	// Triggers recode_jpeg restart tracking with rstp.size() == rstc == 1.
	std::vector<std::uint8_t> jpg = {
		0xFF, 0xD8,
		0xFF, 0xDB, 0x00, 0x43, 0x00,
	};
	jpg.insert(jpg.end(), 64, 16);
	const std::uint8_t tail[] = {
		0xFF, 0xC0, 0x00, 0x0B, 0x08, 0x00, 0x08, 0x00, 0x10, 0x01, 0x01, 0x11, 0x00,
		0xFF, 0xC4, 0x00, 0x1F, 0x00,
		0x00, 0x01, 0x05, 0x01, 0x01, 0x01, 0x01, 0x01, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
		0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09, 0x0A, 0x0B,
		0xFF, 0xC4, 0x00, 0x14, 0x10,
		0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
		0x00,
		0xFF, 0xDD, 0x00, 0x04, 0x00, 0x01,
		0xFF, 0xDA, 0x00, 0x08, 0x01, 0x01, 0x00, 0x00, 0x3F, 0x00,
		0x1F, 0xFF, 0xD0, 0x1F,
		0xFF, 0xD9,
	};
	jpg.insert(jpg.end(), std::begin(tail), std::end(tail));

	std::vector<std::uint8_t> pjg;
	std::string err;
	REQUIRE(packjpg::convert_memory(jpg.data(), jpg.size(), pjg, &err));
	REQUIRE(pjg.size() >= 2 && pjg[0] == 'J' && pjg[1] == 'S');

	std::vector<std::uint8_t> restored;
	REQUIRE(packjpg::convert_memory(pjg.data(), pjg.size(), restored, &err));
	REQUIRE(restored == jpg);
}

TEST_CASE("library: header marker prefix, discard_meta pre-validation, and DQT trailing-byte checks") {
	const auto base_jpg = make_minimal_jpeg();
	const auto build_pjg_with_hdr = [&](const std::vector<std::uint8_t>& raw_hdr) {
		CodecContext ctx;
		ctx.str_in = std::make_unique<MemoryReader>(base_jpg.data(), base_jpg.size());
		unsigned char magic[2] = {0, 0};
		ctx.str_in->read(magic, 2);
		ctx.filetype = F_JPG;
		ctx.reset_buffers();
		REQUIRE(read_jpeg(ctx));
		REQUIRE(decode_jpeg(ctx));
		REQUIRE(check_value_range(ctx));
		REQUIRE(adapt_icos(ctx));
		REQUIRE(predict_dc(ctx));
		REQUIRE(calc_zdst_lists(ctx));
		ctx.hdrdata = raw_hdr;
		auto out = std::make_unique<MemoryWriter>();
		MemoryWriter* out_ptr = out.get();
		ctx.str_out = std::move(out);
		REQUIRE(pack_pjg(ctx));
		return out_ptr->take_data();
	};

	const std::vector<std::uint8_t> orig_hdr(base_jpg.begin() + 2, base_jpg.end() - 3);
	std::vector<std::uint8_t> out;
	std::string err;

	// S2: non-0xFF segment prefix in PJG header is rejected
	// (encode directly to simulate a crafted stream bypassing pack_pjg)
	auto bad_prefix_hdr = orig_hdr;
	bad_prefix_hdr[0] = 0x00;
	MemoryWriter ari_out;
	ari_out.write_byte('J');
	ari_out.write_byte('S');
	ari_out.write_byte(kAppVersion);
	{
		ArithmeticEncoder enc(ari_out);
		model_s model(257, 256, 1, 255);
		for (unsigned char b : bad_prefix_hdr) {
			encode_ari(&enc, &model, b);
			model.shift_context(b);
		}
		encode_ari(&enc, &model, 256);
		enc.finalize();
	}
	const auto bad_prefix_pjg = ari_out.take_data();
	REQUIRE(!packjpg::convert_memory(bad_prefix_pjg.data(), bad_prefix_pjg.size(), out, &err, false, 1));
	REQUIRE_EQ(err, std::string("invalid marker prefix in header data"));

	// S4: forbidden SOF3 marker in PJG header is rejected even with discard_meta = true
	std::vector<std::uint8_t> sof3_hdr = {0xFF, 0xC3, 0x00, 0x02};
	sof3_hdr.insert(sof3_hdr.end(), orig_hdr.begin(), orig_hdr.end());
	const auto sof3_pjg = build_pjg_with_hdr(sof3_hdr);
	REQUIRE(!packjpg::convert_memory(sof3_pjg.data(), sof3_pjg.size(), out, &err, false, 1));
	REQUIRE(!packjpg::convert_memory(sof3_pjg.data(), sof3_pjg.size(), out, &err, true, 1));

	// C9: jpg_parse_jfif rejects standalone 1-byte Pq/Tq DQT segment directly
	CodecContext dqt_ctx;
	const std::uint8_t short_dqt[] = {0xFF, 0xDB, 0x00, 0x03, 0x00};
	REQUIRE(!jpg_parse_jfif(dqt_ctx, 0xDB, sizeof(short_dqt), short_dqt, false));
	REQUIRE_EQ(dqt_ctx.errormessage, std::string("size mismatch in dqt marker"));
}

TEST_CASE("library: read_jpeg preserves severe RST warning when rst_order_err is set") {
	// Leading RST0 triggers rst_order_err; 256 trailing RST markers trigger the severe warning.
	auto jpg = make_minimal_jpeg();
	jpg.resize(jpg.size() - 3);
	jpg.push_back(0xFF);
	jpg.push_back(0xD0);
	jpg.push_back(0x1F);
	for (std::size_t i = 0; i < 256; ++i) {
		jpg.push_back(0xFF);
		jpg.push_back(static_cast<unsigned char>(0xD0u + ((1u + i) % 8u)));
	}
	jpg.push_back(0xFF);
	jpg.push_back(0xD9);

	CodecContext ctx;
	ctx.str_in = std::make_unique<MemoryReader>(jpg.data(), jpg.size());
	unsigned char magic[2] = {0, 0};
	ctx.str_in->read(magic, 2);
	ctx.filetype = F_JPG;
	ctx.reset_buffers();
	REQUIRE(read_jpeg(ctx));
	REQUIRE_EQ(ctx.errorlevel, 1);
	REQUIRE_EQ(ctx.errormessage, std::string("Severe false use of RST markers (256)"));
	REQUIRE(!ctx.rst_err.empty() && ctx.rst_err[0] == 255);
}

TEST_CASE("library: S1 tighter PJG block bound and S5 duplicate custom-settings rejection") {
	// S5: duplicate 0x00 custom-settings prefix blocks are rejected
	const std::uint8_t dup_custom[] = {
		'J', 'S',
		0x00, 6, 6, 6, 6, 10, 10, 10, 10,
		0x00, 6, 6, 6, 6, 10, 10, 10, 10,
		kAppVersion, 0x00, 0x00, 0x00,
	};
	std::vector<std::uint8_t> out;
	std::string err;
	REQUIRE(!packjpg::convert_memory(dup_custom, sizeof(dup_custom), out, &err, false, 1));
	REQUIRE_EQ(err, std::string("duplicate custom settings in header"));

	// S1: crafted 700-byte PJG claiming 8192x8192 (1,048,576 blocks > 700*256+4096) is rejected before alloc
	std::vector<std::uint8_t> hdr = {0xFF, 0xDB, 0x00, 0x43, 0x00, 16};
	hdr.insert(hdr.end(), 63, 0);
	const std::uint8_t tail[] = {
		0xFF, 0xC0, 0x00, 0x0B, 0x08, 0x20, 0x00, 0x20, 0x00, 0x01, 0x01, 0x11, 0x00,
		0xFF, 0xC4, 0x00, 0x14, 0x00, 0x01, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0x00,
		0xFF, 0xC4, 0x00, 0x14, 0x10, 0x01, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0x00,
		0xFF, 0xDA, 0x00, 0x08, 0x01, 0x01, 0x00, 0x00, 0x3F, 0x00,
	};
	hdr.insert(hdr.end(), std::begin(tail), std::end(tail));
	MemoryWriter ari_out;
	ari_out.write_byte('J');
	ari_out.write_byte('S');
	ari_out.write_byte(kAppVersion);
	{
		ArithmeticEncoder enc(ari_out);
		model_s model(257, 256, 1, 255);
		for (unsigned char b : hdr) {
			encode_ari(&enc, &model, b);
			model.shift_context(b);
		}
		encode_ari(&enc, &model, 256);
		enc.finalize();
	}
	auto small_pjg = ari_out.take_data();
	small_pjg.resize(700, 0x00);

	CodecContext s1_ctx;
	s1_ctx.str_in = std::make_unique<MemoryReader>(small_pjg.data(), small_pjg.size());
	unsigned char magic[2] = {0, 0};
	s1_ctx.str_in->read(magic, 2);
	s1_ctx.filetype = F_PJG;
	s1_ctx.reset_buffers();
	REQUIRE(!unpack_pjg(s1_ctx));
	REQUIRE_EQ(s1_ctx.errormessage, std::string("image dimensions exceed maximum supported size"));
	REQUIRE(s1_ctx.colldata[0][0].empty());
}

