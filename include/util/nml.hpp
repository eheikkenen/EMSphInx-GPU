/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                     *
 * Copyright (c) 2019-2019, De Graef Group, Carnegie Mellon University *
 * All rights reserved.                                                *
 *                                                                     *
 * Author: William C. Lenthe                                           *
 *                                                                     *
 * This package is free software; you can redistribute it and/or       *
 * modify it under the terms of the GNU General Public License as      *
 * published by the Free Software Foundation; either version 2 of the  *
 * License, or (at your option) any later version.                     *
 *                                                                     *
 * This program is distributed in the hope that it will be useful,     *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of      *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the       *
 * GNU General Public License for more details.                        *
 *                                                                     *
 * You should have received a copy of the GNU General Public License   *
 * along with this program; if not, check the Free Software Foundation *
 * website: <https://www.gnu.org/licenses/old-licenses/gpl-2.0.html>   *
 *                                                                     *
 *                                                                     *
 * Interested in a commercial license? Contact:                        *
 *                                                                     *
 * Center for Technology Transfer and Enterprise Creation              *
 * 4615 Forbes Avenue, Suite 302                                       *
 * Pittsburgh, PA 15213                                                *
 *                                                                     *
 * phone. : 412.268.7393                                               *
 * email  : innovation@cmu.edu                                         *
 * website: https://www.cmu.edu/cttec/                                 *
 *                                                                     *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef _NML_H_
#define _NML_H_

#include <string>
#include <istream>
#include <vector>
#include <map>
#include <type_traits>

#define NML_USE_H5
#ifdef NML_USE_H5
	#include "H5Cpp.h"
#endif

#include <variant>

namespace nml {
	using Variant = std::variant<bool, int, double, std::string>;

	//a token is a name value pair with the value a vector of variants
	struct Value : public std::vector<Variant> {
		mutable bool used = false;
		void setUsed() const { used = true; }
		bool wasUsed() const { return used; }
	};

	//a namelist is a collection of key/value pairs (with case insensitive keys)
	class NameList : private std::map<std::string, Value> {
		std::vector<std::string> fileLines;//original file

		//@brief  : convert a string to lower case
		//@param s: string to convert
		//@return : lowercase string
		static std::string ToLower(std::string s);// {std::transform(s.begin(), s.end(), s.begin(), [](char c){return std::tolower(c);}); return s;}

		//@brief    : find the first token with a given key
		//@param nm : key to search for
		//@return   : token with specified key (throws if not found)
		//@note     : write acces isn't public facing
		Value      & at(const std::string nm);

		public:
			//@brief: construct an empty namelist
			NameList() {}

			//@brief   : construct a namelist from a file
			//@param nm: file name to read from
			NameList(const std::string nm) {read(nm);}

			//@brief   : read a namelist file
			//@param is: istream to read namelist from
			//@param cm: comment characters (ignore lines if the first character after white space is in cm)
			void read(std::istream& is, std::string cm = "!");

			//@brief   : read a namelist file
			//@param nm: filename of namelist to read
			//@param cm: comment characters (ignore lines if the first character after white space is in cm)
			void read(std::string nm, std::string cm = "!");

			//@brief    : find the first token with a given key
			//@param nm : key to search for
			//@return   : token with specified key (throws if not found)
			Value const& at(const std::string nm) const;

			//@brief    : attempt to parse a bool from a list of namelist parameters
			//@param nm : key to search for
			//@return   : parsed bool (throws if not found)
			bool        getBool  (std::string nm) {
				Value& v = at(nm);
				v.setUsed();
				try {
					return std::get<bool>(v[0]);
				} catch (...) {
					throw std::runtime_error("key `" + nm + "` is not a bool");
				}
			}

			//@brief    : attempt to parse a int from a list of namelist parameters
			//@param nm : key to search for
			//@return   : parsed int (throws if not found)
			int         getInt   (std::string nm) {
				Value& v = at(nm);
				v.setUsed();
				try {
					if(std::holds_alternative<int>(v[0])) return std::get<int>(v[0]);
					if(std::holds_alternative<double>(v[0])) {
						const double dv = std::get<double>(v[0]);
						const int iv = static_cast<int>(dv);
						if(static_cast<double>(iv) == dv) return iv;
					}
					throw std::runtime_error("key `" + nm + "` is not an int");
				} catch (...) {
					throw std::runtime_error("key `" + nm + "` is not an int");
				}
			}

			//@brief    : attempt to parse a double from a list of namelist parameters
			//@param nm : key to search for
			//@return   : parsed double (throws if not found)
			double      getDouble(std::string nm) {
				Value& v = at(nm);
				v.setUsed();
				try {
					if(std::holds_alternative<double>(v[0])) return std::get<double>(v[0]);
					if(std::holds_alternative<int>(v[0])) return static_cast<double>(std::get<int>(v[0]));
					throw std::runtime_error("key `" + nm + "` is not a double");
				} catch (...) {
					throw std::runtime_error("key `" + nm + "` is not a double");
				}
			}

			//@brief    : attempt to parse a string from a list of namelist parameters
			//@param nm : key to search for
			//@return   : parsed string (throws if not found)
			std::string getString(std::string nm) {
				Value& v = at(nm);
				v.setUsed();
				try {
					return std::get<std::string>(v[0]);
				} catch (...) {
					throw std::runtime_error("key `" + nm + "` is not a string");
				}
			}

			//@brief    : attempt to parse a list fo bool from a list of namelist parameters
			//@param nm : key to search for
			//@return   : parsed bools (throws if not found)
			template<typename T>
			std::vector<T> getValues(std::string nm) {
				std::vector<T> ret;
				Value& key = at(nm);
				key.setUsed();
				for(const auto& v : key) {
					if constexpr(std::is_same_v<T, double>) {
						if(std::holds_alternative<double>(v)) {
							ret.push_back(std::get<double>(v));
						} else if(std::holds_alternative<int>(v)) {
							ret.push_back(static_cast<double>(std::get<int>(v)));
						} else {
							throw std::runtime_error("key `" + nm + "` contains a non-numeric value");
						}
					} else if constexpr(std::is_same_v<T, int>) {
						if(std::holds_alternative<int>(v)) {
							ret.push_back(std::get<int>(v));
						} else if(std::holds_alternative<double>(v)) {
							const double dv = std::get<double>(v);
							const int iv = static_cast<int>(dv);
							if(static_cast<double>(iv) != dv) throw std::runtime_error("key `" + nm + "` contains a non-integral numeric value");
							ret.push_back(iv);
						} else {
							throw std::runtime_error("key `" + nm + "` contains a non-numeric value");
						}
					} else {
						ret.push_back(std::get<T>(v));
					}
				}
				return ret;
			}
			std::vector<bool> getBools(std::string nm) { return getValues<bool>(nm); }
			std::vector<int> getInts(std::string nm) { return getValues<int>(nm); }
			std::vector<double> getDoubles(std::string nm) { return getValues<double>(nm); }
			std::vector<std::string> getStrings(std::string nm) { return getValues<std::string>(nm); }

			//@brief : check if there are unused tokens
			//@return: false if all tokens have been parse (via get___), false otherwise
			bool fullyParsed() const;

			//@brief : get a list of unused tokens
			//@return: names of all unused tokens
			std::string unusedTokens() const;

		#ifdef NML_USE_H5
			//@brief    : write all parsed tokens to an hdf file
			//@param grp: hgf group to write values to
			void writeParameters(H5::Group grp);

			//@brief    : write the raw file to a dataset
			//@param grp: hgf group to create dataset in
			//@param nm : name of dataset to write
			void writeFile(H5::Group grp, std::string nm) const;
		#endif
	};
}

////////////////////////////////////////////////////////////////////////////////
//                           Implementation Details                           //
////////////////////////////////////////////////////////////////////////////////

#include <fstream>
#include <sstream>
#include <algorithm>
#include <cctype>

namespace nml {

	

	namespace detail {
		//@brief: check if a string can be converted to the templated type
		//@param str: string to check
		//@param val: location to write parsed value
		//@return   : true if a value was successfully parsed, false otherwise
		template<typename T>
		bool tryParse(std::string str, T& val) {
			std::istringstream iss(str);//wrap string with istringstream
			iss >> std::noskipws >> val;//try to parse as 'T' without skipping white space
			return iss.eof() && !iss.fail();//make sure there wasn't an error and we consumed the entire string
		}
	}

	//@brief  :convert a string to lower case
	//@param s: string to convert
	//@return : lowercase string
	std::string NameList::ToLower(std::string s) {
		std::transform(s.begin(), s.end(), s.begin(), [](char c){return std::tolower(c);});
		return s;
	}

	//@brief   : read a namelist file
	//@param is: istream to read namelist from
	//@param cm: comment characters (ignore lines if the first character after white space is in cm)
	void NameList::read(std::istream& is, std::string cm) {
		this->clear();
		char space, delim;
		std::string line, key, tok;
		size_t lineNum = 0;
		std::getline(is, line);//for now just skip the first line
		fileLines.push_back(line);
		if(line.empty() ? false : std::string::npos != line.find('=')) throw std::runtime_error("namelist files cannot have key value pairs in the first line");
		++lineNum;
		bool gotComma = true;//was there a comma on the previous line
		while(std::getline(is, line)) {//loop over lines while the input stream is good
			//handle empty and comment lines
			++lineNum;
			fileLines.push_back(line);
			if(line.empty()) continue;//skip empty lines
			if(std::string::npos != cm.find_first_of(line.front())) continue;//skip comment lines
			if(0 == line.compare(" /")) continue;//final line

			//wrap line as input string stream
			std::istringstream iss(line);

			//make sure there was a comma before this token (or it was the first token) and check if there is one afterwards
			if(!gotComma) throw std::runtime_error("missing comma between previous entry and namelist line " + std::to_string(lineNum) + " \"" + line + "\"");
			gotComma = false;//clear flag in case we reverse all the way through the line
			iss.seekg(-1,std::ios::end);//move to end of line
			const std::streamoff len = iss.tellg();//get length
			for(std::streamoff i = 0; i <= len; i++) {//reverse loop over iss
				if(std::isspace(iss.peek())) {//keep reversing through whitespace
					iss.unget();
				} else {//this is an actual characater
					gotComma = ',' == iss.peek();//check if the last non-white space character is a comma
					iss.seekg(0);//return to begining
					iss.clear();//clear eof bit
					break;//we're done
				}
			}

			//extract " key = " and make sure it isn't a duplicate
			if(!(iss >> std::noskipws >> space >> key >> std::skipws >> delim >> std::noskipws)) throw std::runtime_error("error parsing line '" + line + "' from name list");
			if(space != ' ') throw std::runtime_error("missing leading space in namelist line " + std::to_string(lineNum) + " \"" + line + "\"");
			key = ToLower(key);
			if(this->find(key) != this->end()) throw std::runtime_error("key \"" + key + "\" was defined twice in the name list");
			if(delim != '=') throw std::runtime_error("bad delimeter (expected '=') in namelist line " + std::to_string(lineNum) + " \"" + line + "\"");
			while(std::isspace(iss.peek()) && iss) iss.get();//skip all whitespce after '=' before value

			//now extract comma delimited tokens from the reaminging input stream
			//in the future (c++14/17) this probably be updated with std::quoted
			Value val;
			if('\'' == iss.peek()) {//we have strings to extract
				iss.get();//skip '
				while(iss.good()) {
					//traverse looking for next unescaped '
					char c;
					tok.clear();//create an empty string to accumlate into
					bool found = false;
					while(iss >> std::noskipws >> c) {//preserve spaces inside every quoted string
						if('\'' == c) {//we may have found a closing (unescaped quote)
							if(tok.empty() ? true : '\\' != tok.back()) {
								found = true;//closing found
								break;//we're done
							} else {
								tok.pop_back();//remove escapement
							}
						}
						tok += c;//accumulate characters into token
					}

					//make sure we found the end of the string and save
					if(!found) throw std::runtime_error("no closing quote for a token in line " + std::to_string(lineNum) + " \"" + line + "\"");
					val.emplace_back(tok);//save token

					//advance to the start of the next string
					if(iss >> std::skipws >> delim) {
						if(',' != delim) throw std::runtime_error("unexpected delimiter between strings in line " + std::to_string(lineNum) + " \"" + line + "\"");
						if(iss >> std::skipws >> delim) {
							if('\'' != delim) throw std::runtime_error("unexpected delimiter string opening in line " + std::to_string(lineNum) + " \"" + line + "\"");
						}
					}
				}
			} else {//we have string representations of booleans, integers, or floating point numbers to extract
				while(std::getline(iss, tok, ',')) {//tokenize
					//clean up token string
					tok.erase(std::remove_if(tok.begin(), tok.end(), [](const char& c){return std::isspace(c);}), tok.end());//trim white space
					std::transform(tok.begin(), tok.end(), tok.begin(), [](char c){return std::tolower(c);});//convert to lower case

					//attempt to parse
					if(!tok.empty()) {
						int vI;
						double vD;
						if(0 == tok.compare(".true.")) {//first check fortran style logical
							val.emplace_back(true);
						} else if(0 == tok.compare(".false.")) {
							val.emplace_back(false);
						} else if(detail::tryParse<double>(tok, vD)) {//if it isn't a logical it must be a number
							if(detail::tryParse<int>(tok, vI)) {//strings parse-able as int are a subset of string parse-able as fp
								val.emplace_back(vI);
							} else {
								val.emplace_back(vD);
							}
						} else {
							throw std::runtime_error("couldn't parse token \"" + tok + "\" from line " + std::to_string(lineNum) + " \"" + line + "\" as bool, int, or float (strings must be in single quotes, e.g. key = 'value')");
						}
					}
				}

				//check for a mix of parsed types
				bool hasBool = false, hasNumeric = false;
				for(const auto& v : val) {
					if(std::holds_alternative<bool>(v)) {
						hasBool = true;
					} else if (std::holds_alternative<int>(v) || std::holds_alternative<double>(v)) {
						hasNumeric = true;
					}
				}

				//check for mixed types
				if(hasBool && hasNumeric) {
					throw std::runtime_error("line " + std::to_string(lineNum) + " \"" + line + "\" has a mix of numbers and booleans");
				}

				//int + double ==> double
				if (std::any_of(val.begin(), val.end(), [](const auto& v){ return std::holds_alternative<int>(v); }) &&
					std::any_of(val.begin(), val.end(), [](const auto& v){ return std::holds_alternative<double>(v); })) {
					for(auto& v : val) {
						if(std::holds_alternative<int>(v)) {
							v = static_cast<double>(std::get<int>(v));
						}
					}
				}
			}

			//save key/value pair
			// if(1 != val.size()) throw std::runtime_error("only scalar inputs are currently supported");
			this->operator[](key) = val;
		}
	}

	//@brief   : read a namelist file
	//@param nm: filename of namelist to read
	//@param cm: comment characters (ignore lines if the first character after white space is in cm)
	void NameList::read(std::string nm, std::string cm) {
		std::ifstream is(nm);
		read(is, cm);
	}

	//@brief    : find the first token with a given key
	//@param nm : key to search for
	//@return   : token with specified key (throws if not found)
	//@note     : write acces isn't public facing
	Value      & NameList::at(const std::string nm)       {
		try {
			return std::map<std::string, Value>::at(ToLower(nm));
		} catch (std::out_of_range&) {
			throw std::runtime_error("couldn't find `" + nm + "' in namelist");
		}
	}

	//@brief    : find the first token with a given key
	//@param nm : key to search for
	//@return   : token with specified key (throws if not found)
	Value const& NameList::at(const std::string nm) const {
		try {
			return std::map<std::string, Value>::at(ToLower(nm));
		} catch (std::out_of_range&) {
			throw std::runtime_error("couldn't find `" + nm + "' in namelist");
		}
	}

	//@brief    : attempt to parse a list fo bool from a list of namelist parameters
	//@param nm : key to search for
	//@return   : parsed bools (throws if not found)
	

	//@brief : check if there are unused tokens
	//@return: false if all tokens have been parse (via get___), false otherwise
	bool NameList::fullyParsed() const {
		return std::all_of(this->cbegin(), this->cend(), [](const auto& p){return p.second.wasUsed();});		
	}

	//@brief : get a list of unused tokens
	//@return: names of all unused tokens
	std::string NameList::unusedTokens() const {
		std::string unused;
		for(const auto& [key, value] : *this) {
			if(!value.wasUsed()) {
				if(!unused.empty()) unused += ',';
				unused += key;
			}
		}
		return unused;
	}

#ifdef NML_USE_H5
	//@brief    : write all parsed tokens to an hdf file
	//@param grp: hgf group to write values to
	void NameList::writeParameters(H5::Group grp) {
		//loop over key/value pairs writing values of anything that was actually parsed
		for(auto const& [key, val] : *this) {
			if(val.wasUsed()) {//check if this value was used
				if (val.empty()) continue;

				const auto& first_val = val[0];
				if (std::holds_alternative<bool>(first_val)) {
					std::vector<bool> vBool = getValues<bool>(key);
					std::vector<hbool_t> vals(vBool.begin(), vBool.end());
					hsize_t dims[1] = {vals.size()};
					grp.createDataSet(key, H5::PredType::NATIVE_HBOOL, H5::DataSpace(1, dims)).write(vals.data(), H5::PredType::NATIVE_HBOOL);
				} else if (std::holds_alternative<int>(first_val)) {
					std::vector<int> vals = getValues<int>(key);
					hsize_t dims[1] = {vals.size()};
					grp.createDataSet(key, H5::PredType::NATIVE_INT, H5::DataSpace(1, dims)).write(vals.data(), H5::PredType::NATIVE_INT);
				} else if (std::holds_alternative<double>(first_val)) {
					std::vector<double> vals = getValues<double>(key);
					hsize_t dims[1] = {vals.size()};
					grp.createDataSet(key, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(1, dims)).write(vals.data(), H5::PredType::NATIVE_DOUBLE);
				} else if (std::holds_alternative<std::string>(first_val)) {
					std::vector<std::string> vStr = getValues<std::string>(key);
					std::vector<char const*> vals;
					for(const std::string& s : vStr) vals.push_back(s.data());
					hsize_t dims[1] = {vals.size()};
					grp.createDataSet(key, H5::StrType(0, H5T_VARIABLE), H5::DataSpace(1, dims)).write(vals.data(), H5::StrType(0, H5T_VARIABLE));
				}
			}
		}

		//write an attribute with any unused values
		std::string unused = unusedTokens();
		if(!unused.empty()) grp.createAttribute("Unused Tokens", H5::StrType(0, H5T_VARIABLE), H5::DataSpace(H5S_SCALAR)).write(H5::StrType(0, H5T_VARIABLE), unused);
	}

	//@brief    : write the raw file to a dataset
	//@param grp: hgf group to create dataset in
	//@param nm : name of dataset to write
	void NameList::writeFile(H5::Group grp, std::string nm) const {
		std::vector<char const*> vals;
		for(const std::string& s : fileLines) vals.push_back(s.data());
		hsize_t dims[1] = {vals.size()};
		grp.createDataSet(nm, H5::StrType(0, H5T_VARIABLE), H5::DataSpace(1, dims)).write(vals.data(), H5::StrType(0, H5T_VARIABLE));
	}

#endif

}

#endif//_NML_H_
