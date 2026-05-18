// Copyright (c) 2026 Thomas Klietsch, all rights reserved.
//
// Licensed under the GNU Lesser General Public License, version 3.0 or later
//
// This program is free software: you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public License
// as published by the Free Software Foundation, either version 3 of
// the License, or ( at your option ) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
// GNU Lesser General Public License for more details.
//
// You should have received a copy of the GNU Lesser General
// Public License along with this program.If not, see < https://www.gnu.org/licenses/>. 

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <immintrin.h>
#include <iostream>
#include <memory>
#include <omp.h>

class GrayScott final {

private:

	// Dimensions of data
	std::uint16_t const data_width;
	std::uint16_t const data_height;

	// Current data
	std::shared_ptr<std::float_t[]> data_u{ nullptr };
	std::shared_ptr<std::float_t[]> data_v{ nullptr };

	// Scratch (interim) memory
	std::shared_ptr<std::float_t[]> temp_u{ nullptr };
	std::shared_ptr<std::float_t[]> temp_v{ nullptr };

	// Values from zero to one, not all values give good results.
	std::float_t const f;
	std::float_t const k;

	// Opposing edges are including in calculations.
	bool const f_wrap_edge;

	// Scale the size/thickness the patterns.
	std::float_t const d_u;
	std::float_t const d_v;

	// Explicit Euler step size
	std::float_t const delta{ 0.1f };

public:

	GrayScott() = delete;

	GrayScott(
		std::uint16_t const data_width,
		std::uint16_t const data_height,
		std::float_t const f,
		std::float_t const k,
		bool const f_wrap_edge,
		std::float_t const scalar
	)
		: data_width( data_width )
		, data_height( data_height )
		, f( std::clamp( f, 0.f, 1.f ) )
		, k( std::clamp( k, 0.f, 1.f ) )
		, f_wrap_edge( f_wrap_edge )
		// Clamp to reasonable values
		, d_u( std::clamp( scalar, 0.15f, 3.f ) )
		, d_v( std::clamp( scalar, 0.15f, 3.f ) )
		// AVX2 constants
		, width( _mm256_set1_epi32( data_width ) )
		, width_minus1( _mm256_set1_epi32( data_width - 1 ) )
		, height( _mm256_set1_epi32( data_height ) )
		, height_minus1( _mm256_set1_epi32( data_height - 1 ) )
	{
		if ( ( data_width < 5 ) || ( data_height < 5 ) ) {
			std::cout << "Fatal error! Data height and/or width too small.\n";
			std::exit( EXIT_FAILURE );
		}

		data_u = std::make_shared<std::float_t[]>( data_width * data_height, 1.f );
		data_v = std::make_shared<std::float_t[]>( data_width * data_height, 0.f );

		temp_u = std::make_shared<std::float_t[]>( data_width * data_height );
		temp_v = std::make_shared<std::float_t[]>( data_width * data_height );

		if ( !data_u || !data_v || !temp_u || !temp_v ) {
			std::cout << "Fatal error! Not enough memory.\n";
			std::exit( EXIT_FAILURE );
		}

		// Add a growth seed.
		// Setting adjacent pixels works better than a single pixel.
		std::uint16_t const px = std::floor( data_width / 2 );
		std::uint16_t const py = std::floor( data_height / 2 );
		data_v[px + py * data_width] = 1.f;
		data_v[px + ( py + 1 ) * data_width] = 1.f;
		data_v[px + 1 + py * data_width] = 1.f;
		data_v[px + 1 + ( py + 1 ) * data_width] = 1.f;
	};

	void iterate(
		std::uint32_t const max_iteration
	) {
		// Only process valid data.
		if ( !data_u || !data_v || !temp_u || !temp_v )
			return;

		// Nothing to process
		if ( !max_iteration )
			return;

		if ( f_wrap_edge ) {
			for ( std::uint32_t i{ 0 }; i < max_iteration; ++i ) {
#pragma omp parallel for schedule ( dynamic )
				for ( std::int16_t y = 0; y < data_height; ++y ) {
					for ( std::int16_t x = 0; x < data_width; ++x ) {
						std::uint32_t const index = x + y * data_width;
						std::float_t const u = data_u[index];
						std::float_t const v = data_v[index];

						if ( x > 0 && y > 0 && x < data_width - 1 && y < data_height - 1 ) {
							std::float_t const deriv_u = d_u * Laplacian_Inner( x, y, data_u ) - u * v * v + f * ( 1.f - u );
							std::float_t const deriv_v = d_v * Laplacian_Inner( x, y, data_v ) * 0.5f + u * v * v - v * ( f + k );
							temp_u[index] = std::clamp( u + delta * deriv_u, 0.f, 1.f );
							temp_v[index] = std::clamp( v + delta * deriv_v, 0.f, 1.f );
						}
						else {
							std::float_t const deriv_u = d_u * Laplacian_Edge( x, y, data_u ) - u * v * v + f * ( 1.f - u );
							std::float_t const deriv_v = d_v * Laplacian_Edge( x, y, data_v ) * 0.5f + u * v * v - v * ( f + k );
							temp_u[index] = std::clamp( u + delta * deriv_u, 0.f, 1.f );
							temp_v[index] = std::clamp( v + delta * deriv_v, 0.f, 1.f );
						}
					}
				}
				std::swap( data_u, temp_u );
				std::swap( data_v, temp_v );
			}
		}
		else {
			// Edges are left untouched
			for ( std::uint32_t i{ 0 }; i < max_iteration; ++i ) {
#pragma omp parallel for schedule ( dynamic )
				for ( std::int16_t y = 1; y < data_height - 1; ++y ) {
					for ( std::int16_t x = 1; x < data_width - 1; ++x ) {
						std::uint32_t const index = x + y * data_width;
						std::float_t const u = data_u[index];
						std::float_t const v = data_v[index];

						// Reaction rate 
						std::float_t const deriv_u = d_u * Laplacian_Inner( x, y, data_u ) - u * v * v + f * ( 1.f - u );
						std::float_t const deriv_v = d_v * Laplacian_Inner( x, y, data_v ) * 0.5f + u * v * v - v * ( f + k );
						temp_u[index] = std::clamp( u + delta * deriv_u, 0.f, 1.f );
						temp_v[index] = std::clamp( v + delta * deriv_v, 0.f, 1.f );
					}
				}
				std::swap( data_u, temp_u );
				std::swap( data_v, temp_v );
			}
		}

	};

	std::uint16_t get_data_width() const { return data_width; };

	std::uint16_t get_data_height() const { return data_height; };

	// Shared pointer to data_u
	std::shared_ptr<std::float_t[]>& access_u() {
		return data_u;
	};

	// Shared pointer to data_v
	std::shared_ptr<std::float_t[]>& access_v() {
		return data_v;
	};

private:

	// Laplacian constants, square around a central point
	// X axis offsets
	__m256i const dx = _mm256_set_epi32( -1, 0, 1, -1, 1, -1, 0, 1 );
	// Y axis offsets
	__m256i const dy = _mm256_set_epi32( -1, -1, -1, 0, 0, 1, 1, 1 );
	// Laplacian weights
	__m256 const lw = _mm256_set_ps( 0.05f, 0.2f, 0.05f, 0.2f, 0.2f, 0.05f, 0.2f, 0.05f );

	__m256i zero = _mm256_set1_epi32( 0 );

	// Multiplier for memory index
	__m256i width;

	// Edge values
	__m256i width_minus1;
	__m256i height;
	__m256i height_minus1;

	// When x,y > 0 and x,y < data_sizes-1 
	std::float_t Laplacian_Inner(
		std::uint16_t x,
		std::uint16_t y,
		std::shared_ptr<std::float_t[]>& read_data
	) {
		// Generate memory index
		__m256i px = _mm256_add_epi32( _mm256_set1_epi32( x ), dx );
		__m256i py = _mm256_add_epi32( _mm256_set1_epi32( y ), dy );
		__m256i index = _mm256_add_epi32( px, _mm256_mullo_epi32( py, width ) );

		// Get values from memory and scale by weights, 4 = sizeof(float)
		__m256 v = _mm256_mul_ps( _mm256_i32gather_ps( &read_data[0], index, 4 ), lw );

		// Get sum of all elements
		__m128 sum = _mm_add_ps( _mm256_extractf128_ps( v, 1 ), _mm256_castps256_ps128( v ) );
		sum = _mm_add_ps( sum, _mm_movehl_ps( sum, sum ) );
		sum = _mm_add_ss( sum, _mm_shuffle_ps( sum, sum, 0x55 ) );

		// Add centre with weight -1
		return _mm_cvtss_f32( sum ) - read_data[x + y * data_width];
	};

	// When x,y = 0 and x,y = data_sizes-1 
	std::float_t Laplacian_Edge(
		std::uint16_t x,
		std::uint16_t y,
		std::shared_ptr<std::float_t[]>& read_data
	) {
		// Generate memory index
		__m256i px = _mm256_add_epi32( _mm256_set1_epi32( x ), dx );
		__m256i py = _mm256_add_epi32( _mm256_set1_epi32( y ), dy );
		// If x < 0, add width
		__m256i mask = _mm256_cmpgt_epi32( zero, px );
		px = _mm256_add_epi32( px, _mm256_and_si256( mask, width ) );
		// If x >= width, sub width
		mask = _mm256_cmpgt_epi32( px, width_minus1 );
		px = _mm256_sub_epi32( px, _mm256_and_si256( mask, width ) );
		// If y < 0, add height
		mask = _mm256_cmpgt_epi32( zero, py );
		py = _mm256_add_epi32( py, _mm256_and_si256( mask, height ) );
		// If y >= height, sub height
		mask = _mm256_cmpgt_epi32( py, height_minus1 );
		py = _mm256_sub_epi32( py, _mm256_and_si256( mask, height ) );
		__m256i index = _mm256_add_epi32( px, _mm256_mullo_epi32( py, width ) );

		// Get values from memory and scale by weights, 4 = sizeof(float)
		__m256 v = _mm256_mul_ps( _mm256_i32gather_ps( &read_data[0], index, 4 ), lw );

		// Get sum of all elements
		__m128 sum = _mm_add_ps( _mm256_extractf128_ps( v, 1 ), _mm256_castps256_ps128( v ) );
		sum = _mm_add_ps( sum, _mm_movehl_ps( sum, sum ) );
		sum = _mm_add_ss( sum, _mm_shuffle_ps( sum, sum, 0x55 ) );

		// Add centre with weight -1
		return _mm_cvtss_f32( sum ) - read_data[x + y * data_width];
	};

};
