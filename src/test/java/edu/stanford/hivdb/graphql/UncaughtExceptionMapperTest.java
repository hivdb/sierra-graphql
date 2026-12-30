/*

    Copyright (C) 2026 Stanford HIVDB team

    Sierra is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Sierra is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

package edu.stanford.hivdb.graphql;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.io.IOException;

import org.junit.Test;

import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import com.google.gson.JsonSyntaxException;

import jakarta.ws.rs.NotFoundException;
import jakarta.ws.rs.core.MediaType;
import jakarta.ws.rs.core.Response;

public class UncaughtExceptionMapperTest {

	private static JsonObject getError(Response response) {
		assertEquals(MediaType.APPLICATION_JSON_TYPE, response.getMediaType());
		return JsonParser.parseString((String) response.getEntity())
			.getAsJsonObject().getAsJsonArray("errors").get(0).getAsJsonObject();
	}

	@Test
	public void testWebException() {
		assertEquals(404, new UncaughtExceptionMapper().toResponse(new NotFoundException()).getStatus());
	}

	@Test
	public void testInvalidJson() {
		Response response = new UncaughtExceptionMapper().toResponse(new JsonSyntaxException("secret"));
		assertEquals(400, response.getStatus());
		JsonObject error = getError(response);
		assertEquals("InvalidRequest", error.get("type").getAsString());
		assertEquals("Request body is not a valid JSON request", error.get("message").getAsString());
		assertFalse(error.has("errorId"));
	}

	@Test
	public void testOtherExceptionHidden() {
		Response response = new UncaughtExceptionMapper().toResponse(new IOException("/etc/secret"));
		assertEquals(500, response.getStatus());
		JsonObject error = getError(response);
		assertEquals("InternalServerError", error.get("type").getAsString());
		assertFalse(response.getEntity().toString().contains("secret"));
		assertTrue(error.get("message").getAsString().contains(error.get("errorId").getAsString()));
	}

}
