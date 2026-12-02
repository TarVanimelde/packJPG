#include "codec_context.h"
#include "codec_pipeline.h"

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <new>
#include <string>
#include <vector>

#if defined(__EMSCRIPTEN__)
#include <emscripten/emscripten.h>
#define PJG_WASM_EXPORT EMSCRIPTEN_KEEPALIVE
#elif defined(__GNUC__) || defined(__clang__)
#define PJG_WASM_EXPORT __attribute__((visibility("default")))
#else
#define PJG_WASM_EXPORT
#endif

namespace {

std::string& last_error_storage()
{
	static std::string err;
	return err;
}

void set_last_error( const char* msg ) noexcept
{
	try {
		last_error_storage() = ( msg != nullptr ) ? msg : "unknown error";
	} catch ( ... ) {
	}
}

} // namespace

extern "C" {

PJG_WASM_EXPORT std::uint8_t* pjg_wasm_alloc( std::size_t size )
{
	return static_cast<std::uint8_t*>( std::malloc( ( size > 0u ) ? size : 1u ) );
}

PJG_WASM_EXPORT void pjg_wasm_free( void* ptr )
{
	std::free( ptr );
}

PJG_WASM_EXPORT int pjg_wasm_probe_magic( const std::uint8_t* in_ptr, std::size_t in_size )
{
	if ( ( in_ptr == nullptr ) || ( in_size < 2u ) ) {
		return 0;
	}
	if ( ( in_ptr[ 0 ] == 0xFFu ) && ( in_ptr[ 1 ] == 0xD8u ) ) {
		return 1; // JPEG
	}
	if ( ( in_ptr[ 0 ] == kPjgMagic[ 0 ] ) && ( in_ptr[ 1 ] == kPjgMagic[ 1 ] ) ) {
		return 2; // PJG
	}
	return 0;
}

PJG_WASM_EXPORT int pjg_wasm_convert(
	const std::uint8_t* in_ptr,
	std::size_t in_size,
	std::uint8_t** out_ptr,
	std::size_t* out_size,
	int discard_meta,
	int err_tol )
{
	if ( out_ptr != nullptr ) {
		*out_ptr = nullptr;
	}
	if ( out_size != nullptr ) {
		*out_size = 0u;
	}
	if ( ( out_ptr == nullptr ) || ( out_size == nullptr ) ) {
		set_last_error( "output memory pointers must not be null" );
		return 0;
	}

	try {
		std::vector<std::uint8_t> out_vec;
		std::string err_msg;
		if ( !packjpg::convert_memory( in_ptr, in_size, out_vec, &err_msg, discard_meta != 0, err_tol ) ) {
			set_last_error( err_msg.empty() ? "conversion failed" : err_msg.c_str() );
			return 0;
		}

		const std::size_t alloc_sz = out_vec.empty() ? 1u : out_vec.size();
		auto* buf = static_cast<std::uint8_t*>( std::malloc( alloc_sz ) );
		if ( buf == nullptr ) {
			set_last_error( kMemErrMsg );
			return 0;
		}
		if ( !out_vec.empty() ) {
			std::memcpy( buf, out_vec.data(), out_vec.size() );
		}

		*out_ptr  = buf;
		*out_size = out_vec.size();
		last_error_storage().clear();
		return 1;
	} catch ( const std::bad_alloc& ) {
		set_last_error( kMemErrMsg );
		return 0;
	} catch ( const std::exception& e ) {
		set_last_error( e.what() );
		return 0;
	} catch ( ... ) {
		set_last_error( "unexpected internal exception" );
		return 0;
	}
}

PJG_WASM_EXPORT const char* pjg_wasm_last_error( void )
{
	return last_error_storage().c_str();
}

PJG_WASM_EXPORT const char* pjg_wasm_version( void )
{
	static const std::string name = []() {
		char buf[ 64 ];
		std::snprintf( buf, sizeof( buf ), "%s v%i.%i%s",
			kAppTitle, kAppVersion / 10, kAppVersion % 10, kSubVersion );
		return std::string( buf );
	}();
	return name.c_str();
}

} // extern "C"
