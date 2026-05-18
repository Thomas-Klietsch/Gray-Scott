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
#include <fstream>
#include <iosfwd>
#include <iostream>
#include <memory>
#include <string>

// Convert multiple files to grey scale, using ImageMagick (CLI Linux)
// convert '*.tga' -set filename:fn '%[basename]' -colorspace Gray '%[filename:fn].png'

// Uncompressed 24bit TGA
bool SaveImage(
	std::string const& file_name,
	std::uint16_t const image_width,
	std::uint16_t const image_height,
	std::shared_ptr<std::float_t[]> const& p_data
) {
	if ( p_data == nullptr ) {
		std::cout << "Data is a null pointer\n";
		return false;
	}

	// File output only
	std::ofstream tga_file;
	// If already open, delete content. Binary mode is needed
	tga_file.open( file_name + ".tga", std::ios::trunc | std::ios::binary );
	// Check if file is open
	if ( !tga_file.is_open() ) {
		std::cout << "Could not open file: \"" << file_name << "\"\n";
		return false;
	}

	std::uint32_t const tga_header_size = 18;
	std::uint32_t const n_pixel = image_width * image_height;
	std::uint32_t const tga_data_size = tga_header_size + n_pixel * 3;

	// Create file data, filled with 0
	std::shared_ptr<std::uint8_t[]> p_image = std::make_shared<std::uint8_t[]>( tga_data_size, 0 );
	if ( !p_image ) {
		// TODO add fallback single byte save method
		std::cout << "Not enough memory to save image.\n";
		return false;
	}

	// Set header
	// Comment data size; byte[0] = 0
	// Colour map type; no data in file, byte[1] = 0
	// Data type, uncompressed RGB
	p_image[2] = 2;
	// Colour map origin; byte[3,4] = 0
	// Colour map length; byte[5,6] = 0
	// Colour map depth; byte[7] = 0
	// X origin; byte[8,9] = 0
	// Y origin; byte[10,11] = 0
	// X size
	p_image[12] = static_cast<std::uint8_t>( image_width % 256 );
	p_image[13] = static_cast<std::uint8_t>( image_width / 256 );
	// Y size
	p_image[14] = static_cast<std::uint8_t>( image_height % 256 );
	p_image[15] = static_cast<std::uint8_t>( image_height / 256 );
	// Bits per pixel
	p_image[16] = 24;
	// Image descriptor
	// 32 (bit 5) is screen origin, 0 lower left, 1 upper left
	p_image[17] = 32;

	// Gamma correction
	std::float_t const gamma = 1.f / 2.2f;
	// Generate file data
	for ( std::uint16_t y{ 0 }; y < image_height; ++y )
		for ( std::uint16_t x{ 0 }; x < image_width; ++x ) {
			std::uint32_t const index = x + y * image_width;
			std::float_t const colour = p_data[index]; // Grey scale data
			// TGA uses BGR colour order
			p_image[index * 3 + tga_header_size] =
				static_cast<std::uint8_t>( std::pow( std::clamp( colour, 0.f, 1.f ), gamma ) * 255 );
			p_image[index * 3 + 1 + tga_header_size] =
				static_cast<std::uint8_t>( std::pow( std::clamp( colour, 0.f, 1.f ), gamma ) * 255 );
			p_image[index * 3 + 2 + tga_header_size] =
				static_cast<std::uint8_t>( std::pow( std::clamp( colour, 0.f, 1.f ), gamma ) * 255 );
		}

	// Dump p_data from memory to file
	tga_file.write( (char*)( &p_image[0] ), tga_data_size );
	tga_file.close();

	return true;
};
