#include "read_jplace_newick.hpp"
#include "function_reference.hpp"
#include "remote_file_helper.hpp"
#include "table_function_common.hpp"
#include "duckdb/common/error_data.hpp"
#include "duckdb/common/string_util.hpp"
#include "duckdb/common/vector_size.hpp"
#include "duckdb/main/extension/extension_loader.hpp"
#include "utf8proc_wrapper.hpp"

#include "miint_named_parameter.hpp"

namespace duckdb {

// Extract the "tree" string value from jplace JSON content.
// The jplace format (Matsen et al., 2012) has a top-level "tree" key whose value
// is always a Newick string. The key is found by a text search for the first "tree",
// not by parsing the JSON document; its string value is then decoded as JSON.
std::string ReadJplaceNewickTableFunction::ExtractTreeFromJplaceContent(const std::string &content,
                                                                        const std::string &path) {
	auto pos = content.find("\"tree\"");
	if (pos == std::string::npos) {
		throw IOException("Jplace file '%s' does not contain a 'tree' field", path);
	}

	// Skip past "tree", whitespace, and colon
	pos += 6;
	while (pos < content.size() &&
	       (content[pos] == ' ' || content[pos] == '\t' || content[pos] == '\n' || content[pos] == '\r')) {
		pos++;
	}
	if (pos >= content.size() || content[pos] != ':') {
		throw IOException("Jplace file '%s': malformed 'tree' field (expected ':')", path);
	}
	pos++;
	while (pos < content.size() &&
	       (content[pos] == ' ' || content[pos] == '\t' || content[pos] == '\n' || content[pos] == '\r')) {
		pos++;
	}
	if (pos >= content.size() || content[pos] != '"') {
		throw IOException("Jplace file '%s': 'tree' field value is not a string", path);
	}

	// The value is a JSON string: decode its escapes as JSON defines them. A writer such as Python's
	// json.dump writes every non-ASCII character as \uXXXX, and one above U+FFFF as a surrogate pair.
	pos++;
	std::string result;
	auto refuse = [&](const char *what) {
		throw IOException("Jplace file '%s': 'tree' field %s", path, what);
	};
	auto read_hex4 = [&]() -> uint32_t {
		if (pos + 4 > content.size()) {
			refuse("has an invalid escape (\\u needs four hex digits)");
		}
		uint32_t value = 0;
		for (idx_t i = 0; i < 4; i++) {
			const char c = content[pos + i];
			if (!StringUtil::CharacterIsHex(c)) {
				refuse("has an invalid escape (\\u needs four hex digits)");
			}
			value = (value << 4) | static_cast<uint32_t>(StringUtil::GetHexValue(c));
		}
		pos += 4;
		return value;
	};
	while (true) {
		if (pos >= content.size()) {
			refuse("is not terminated");
		}
		const char c = content[pos];
		if (c == '"') {
			break;
		}
		if (static_cast<unsigned char>(c) < 0x20) {
			// RFC 8259 section 7: a control character must be escaped inside a JSON string.
			refuse("has an unescaped control character");
		}
		if (c != '\\') {
			result += c;
			pos++;
			continue;
		}
		pos++;
		if (pos >= content.size()) {
			refuse("is not terminated");
		}
		const char e = content[pos++];
		switch (e) {
		case '"':
		case '\\':
		case '/':
			result += e;
			break;
		case 'b':
			result += '\b';
			break;
		case 'f':
			result += '\f';
			break;
		case 'n':
			result += '\n';
			break;
		case 'r':
			result += '\r';
			break;
		case 't':
			result += '\t';
			break;
		case 'u': {
			uint32_t code_point = read_hex4();
			if (code_point == 0) {
				refuse("has a \\u0000 escape (a NUL character cannot be part of a name)");
			}
			if (code_point >= 0xDC00 && code_point <= 0xDFFF) {
				refuse("has an unpaired surrogate");
			}
			if (code_point >= 0xD800 && code_point <= 0xDBFF) {
				if (pos + 2 > content.size() || content[pos] != '\\' || content[pos + 1] != 'u') {
					refuse("has an unpaired surrogate");
				}
				pos += 2;
				const uint32_t low = read_hex4();
				if (low < 0xDC00 || low > 0xDFFF) {
					refuse("has an unpaired surrogate");
				}
				code_point = 0x10000 + ((code_point - 0xD800) << 10) + (low - 0xDC00);
			}
			// Surrogates are refused or combined above, so code_point is a scalar value up to U+10FFFF.
			char utf8[4];
			int length = 0;
			const bool encoded = Utf8Proc::CodepointToUtf8(static_cast<int>(code_point), length, utf8);
			D_ASSERT(encoded);
			(void)encoded;
			result.append(utf8, static_cast<size_t>(length));
			break;
		}
		default:
			refuse("has an invalid escape");
		}
	}

	if (result.empty()) {
		throw IOException("Jplace file '%s': 'tree' field is empty", path);
	}

	return result;
}

ReadJplaceNewickTableFunction::Data::Data(const std::vector<std::string> &paths, bool include_fp)
    : file_paths(paths), include_filepath(include_fp) {
	ReadNewickTableFunction::GetSchema(names, types, include_filepath);
}

unique_ptr<FunctionData> ReadJplaceNewickTableFunction::Bind(ClientContext &context, TableFunctionBindInput &input,
                                                             vector<LogicalType> &return_types,
                                                             vector<Identifier> &names) {
	FileSystem &fs = FileSystem::GetFileSystem(context);

	std::vector<std::string> file_paths;

	if (input.inputs[0].IsNull()) {
		throw InvalidInputException("read_jplace_newick: first argument cannot be NULL");
	}
	if (input.inputs[0].type().id() == LogicalTypeId::VARCHAR) {
		auto result = ExpandGlobPatternWithInfo(fs, context, input.inputs[0].ToString());
		file_paths = std::move(result.paths);
	} else if (input.inputs[0].type().id() == LogicalTypeId::LIST) {
		file_paths = ExpandPathList(fs, input.inputs[0], "read_jplace_newick");
	} else {
		throw InvalidInputException("read_jplace_newick: first argument must be VARCHAR or VARCHAR[]");
	}

	// Validate files exist (skip remote paths)
	for (const auto &path : file_paths) {
		if (!miint::RemoteFileHelper::IsRemotePath(path) && !fs.FileExists(path)) {
			throw IOException("File not found: " + path);
		}
	}

	bool include_filepath = ParseIncludeFilepathParameter(input.named_parameters);

	auto data = duckdb::make_uniq<Data>(file_paths, include_filepath);

	for (const auto &name : data->names) {
		names.emplace_back(name);
	}
	for (const auto &type : data->types) {
		return_types.emplace_back(type);
	}

	return data;
}

unique_ptr<GlobalTableFunctionState> ReadJplaceNewickTableFunction::InitGlobal(ClientContext &context,
                                                                               TableFunctionInitInput &input) {
	auto &data = input.bind_data->Cast<Data>();
	auto &fs = FileSystem::GetFileSystem(context);
	return duckdb::make_uniq<GlobalState>(data.file_paths, fs);
}

unique_ptr<LocalTableFunctionState> ReadJplaceNewickTableFunction::InitLocal(ExecutionContext &context,
                                                                             TableFunctionInitInput &input,
                                                                             GlobalTableFunctionState *global_state) {
	return duckdb::make_uniq<LocalState>();
}

void ReadJplaceNewickTableFunction::Execute(ClientContext &context, TableFunctionInput &data_p, DataChunk &output) {
	auto &bind_data = data_p.bind_data->Cast<Data>();
	auto &global_state = data_p.global_state->Cast<GlobalState>();
	auto &local_state = data_p.local_state->Cast<LocalState>();

	idx_t output_idx = 0;

	while (output_idx < STANDARD_VECTOR_SIZE) {
		// Emit remaining rows from current file
		if (local_state.current_row_idx < local_state.current_rows.size()) {
			size_t rows_to_output = std::min<size_t>(STANDARD_VECTOR_SIZE - output_idx,
			                                         local_state.current_rows.size() - local_state.current_row_idx);

			ReadNewickTableFunction::EmitNodeRows(local_state.current_rows, local_state.current_row_idx, rows_to_output,
			                                      output, output_idx, bind_data.include_filepath,
			                                      local_state.current_filepath);

			output_idx += rows_to_output;
			local_state.current_row_idx += rows_to_output;
			continue;
		}

		// Claim next file
		std::string path;
		{
			std::lock_guard<std::mutex> guard(global_state.lock);
			if (global_state.next_file_idx >= global_state.file_paths.size()) {
				break;
			}
			path = global_state.file_paths[global_state.next_file_idx];
			global_state.next_file_idx++;
		}

		local_state.current_filepath = path;

		// Read jplace file as text, extract tree string, parse newick
		std::string content = ReadNewickTableFunction::ReadNewickFile(global_state.fs, path);
		std::string newick_str = ExtractTreeFromJplaceContent(content, path);
		miint::NewickTree tree;
		try {
			// Some jplace files number edges [N] rather than {N}. Strict: an [N] where no edge
			// number can go fails, since a placement could not join to the edge it numbers.
			tree = miint::NewickTree::parse(newick_str, miint::NewickTree::BracketEdgeIds::Strict);
		} catch (const std::exception &e) {
			throw IOException("Error parsing tree from jplace file '%s': %s", path, ErrorData(e).RawMessage());
		}
		local_state.current_rows = ReadNewickTableFunction::TreeToRows(tree);
		local_state.current_row_idx = 0;
	}

	output.SetChildCardinality(output_idx);
}

TableFunction ReadJplaceNewickTableFunction::GetFunction() {
	auto tf = TableFunction("read_jplace_newick", {LogicalType::ANY}, Execute, Bind, InitGlobal, InitLocal);
	AddNamedParameter(tf, "include_filepath", LogicalType::BOOLEAN);
	return tf;
}

void ReadJplaceNewickTableFunction::Register(ExtensionLoader &loader) {
	::miint::reference::Register(loader, GetFunction());
}

} // namespace duckdb
