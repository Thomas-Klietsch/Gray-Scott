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

#include <algorithm>
#include <iostream>
#include <memory>
#include <random>
#include <string>

#include "./gray-scott.hpp"
#include "./save_image.hpp"

void DefaultCentralDot() {
	std::uint16_t const width = 100;
	std::uint16_t const height = 100;

	// Default constructor sets a central "dot"
	GrayScott rd( width, height, 0.03f, 0.06f, true, 1.0f );

	rd.iterate( 40'000 );

	SaveImage( "output", width, height, rd.access_u() );
};

void SeededGlyph() {
	// Random seed
	std::random_device random_device;
	std::uint32_t const seed = random_device();

	// Fixed seed
	// std::uint32_t const seed = 3141592654; // Scalar 0.5

	std::cout << "PRNG seed: " << seed << '\n';

	std::uint16_t const width = 100;
	std::uint16_t const height = 100;

	GrayScott rd( width, height, 0.04f, 0.06f, false, 1.f );

	auto& data_u = rd.access_u();
	auto& data_v = rd.access_v();

	if ( !data_u || !data_v ) {
		std::cout << "Invalid data!\n";
		return;
	}

	// Set default data
	for ( std::uint32_t i{ 0 }; i < width * height;++i ) {
		data_u[i] = 1.f;
		data_v[i] = 0.f;
	}

	// Mersenne_twister
	std::mt19937 generator( seed );
	std::uniform_real_distribution<> distribution( 0.f, 1.f );

	// Add seeds
	for ( std::uint16_t x{ 1 }; x < width - 2; x += 2 )
		for ( std::uint16_t y{ 1 }; y < height - 2; y += 2 )
			// A purely random fill rarely works, using a few random "dots"
			if ( distribution( generator ) > .925f ) {
				data_v[x + y * width] = 1.f;
				data_v[x + ( y + 1 ) * width] = 1.f;
				data_v[x + 1 + y * width] = 1.f;
				data_v[x + 1 + ( y + 1 ) * width] = 1.f;
			}

	rd.iterate( 100'000 );

	// Find minimal and maximal values in data_v
	std::float_t value_min{ 1.f };
	std::float_t value_max{ 0.f };
	for ( std::uint32_t i{ 0 };i < width * height;++i ) {
		value_min = std::min( value_min, data_v[i] );
		value_max = std::max( value_max, data_v[i] );
	}

	std::float_t const base = value_min;
	// Lighten the data (darken after inversion)
	std::float_t const delta = 1.f / ( value_max * .7f - base );
	std::shared_ptr<std::float_t[]> normal_data = std::make_shared<std::float_t[]>( width * height );
	for ( std::uint32_t i{ 0 };i < width * height;++i )
		// 1 - data, to invert grey scale
		normal_data[i] = 1.f - std::clamp( ( data_v[i] - base ) * delta, 0.f, 1.f );

	SaveImage( std::to_string( seed ), width, height, normal_data );
};

int main(
	[[maybe_unused]] int argc,
	[[maybe_unused]] char* argv[]
) {
	// Lowering number of threads might increase performance,
	// as some CPUs clocks down when using AVX2,
	// memory/cache can also affect performance.
	omp_set_dynamic( omp_get_max_threads() );

	// Usage example 1
	DefaultCentralDot();

	// Usage example 2
	SeededGlyph();

	return EXIT_SUCCESS;
};
